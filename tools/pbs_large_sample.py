#!/usr/bin/env python3
"""Build and compare physical L x L, D=8 cases inside a PBS allocation.

Every measured state has at least 10000 global observations. This count is a
sampling budget, not a claim of 10000 statistically independent samples.
"""
import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import socket
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.pbc_protocol import DEFAULT, add_arguments, checkpoint, geometry, methods, protocol_config
from tools.pbc_restart import prepare_restart
MIN_SAMPLES = 10000
STEPS = 10
MPI_LAUNCHER = '/home/apps/anaconda3/bin/mpirun'
MPI_BTL = 'self,vader,tcp'


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def short_host(host):
    return host.lower().split('.')[0]


def management_host(host):
    host = short_host(host)
    return (host in ('localhost', 'cluster2', 'cluster3', 'gateway', 'mu01', 'io01') or
            host.startswith(('head', 'login', 'cluster2-', 'cluster3-')))


def validate_allocation(env=None, hostname=None):
    env = os.environ if env is None else env
    job_id = env.get('PBS_JOBID', '')
    if not re.fullmatch(r'[0-9]+(?:\[[0-9-]*\])?(?:\.[A-Za-z0-9_.-]+)?', job_id):
        raise ValueError('A valid PBS_JOBID is required; submit this program with qsub')
    nodefile_name = env.get('PBS_NODEFILE')
    if not nodefile_name:
        raise ValueError('PBS_NODEFILE is required')
    nodefile = Path(nodefile_name).resolve(strict=True)
    if not nodefile.is_file():
        raise ValueError('PBS_NODEFILE must be a readable regular file')
    hosts = nodefile.read_text(encoding='utf-8').splitlines()
    if not hosts or any(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', host) is None for host in hosts):
        raise ValueError('PBS_NODEFILE must contain one allocated hostname per slot')
    hostname = hostname or socket.gethostname()
    if management_host(hostname) or any(management_host(host) for host in hosts):
        raise ValueError('Execution on head/login/cluster2/cluster3 management hosts is forbidden')
    if short_host(hostname) not in {short_host(host) for host in hosts}:
        raise ValueError('The current hostname is not in the PBS allocation')
    return {'job_id': job_id, 'hostname': hostname, 'nodefile': str(nodefile),
            'hosts': hosts, 'ranks': len(hosts), 'slots_per_host': dict(Counter(hosts))}


def sample_budget(ranks, minimum=MIN_SAMPLES):
    if ranks < 1:
        raise ValueError('The allocation must contain at least one rank')
    if minimum < 10000:
        raise ValueError('At least 10000 global observations are required')
    local = (minimum + ranks - 1) // ranks
    return local, local * ranks


def native_mkl_available():
    return all((Path('/home/apps/anaconda3/lib') / name).is_file()
               for name in ('libmkl_intel_lp64.so', 'libmkl_sequential.so', 'libmkl_core.so'))


def run_environment(source, protocol=None):
    protocol = protocol_config(protocol)
    env = {key: value for key, value in source.items() if not key.startswith('PBC_')}
    if protocol['lattice_size'] >= 8:
        driver = 'gesvdx'
        size, dc = protocol['lattice_size'], protocol['dc']
        gram_shapes = (dc == 12 and size >= 16) or (dc == 20 and size in (12, 16, 24))
        if (gram_shapes and native_mkl_available()
                and env.get('BLAS_BACKEND', 'mkl-sequential') == 'mkl-sequential'):
            env.setdefault('BLAS_BACKEND', 'mkl-sequential')
            driver = 'gesvdx-gram'
        env.setdefault('TNSP_SVD_DRIVER', driver)
    env.update(PBC_J2='0.5', PBC_THERMAL_SWEEPS='30', PBC_DUMP_SAMPLES='false',
               PBC_SR_ENERGY='total', PBC_SR_STEP=str(protocol['sr_step']), PBC_SR_SHIFT='0.001',
               PBC_SR_RTOL='1e-8', PBC_SR_ATOL='1e-12', PBC_SR_MAXITER='1000',
               PBC_SR_SOLVER='auto', PBC_SR_FALLBACK_MAXITER='4000' if protocol['lattice_size'] >= 16 else '0',
               PBC_GRAD_STEP='0.003', PBC_GRAD_DECAY='0.93',
               PBC_GRAD_DECAY_START=str(15 - protocol['start_step']), PBC_GRAD_MIN_STEP='0.0001')
    for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        env[name] = '1'
    return env


def file_sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, record):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(record, indent=2) + '\n', encoding='utf-8')
    os.replace(str(temporary), str(path))


def call_command(command, cwd, env, log_path, timeout=None):
    """All subprocesses are reached only after the allocation guard in main."""
    with log_path.open('x', encoding='utf-8') as log:
        log.write('$ ' + ' '.join(shlex.quote(str(part)) for part in command) + '\n')
        log.flush()
        result = subprocess.run([str(part) for part in command], cwd=cwd, env=env,
                                stdout=log, stderr=subprocess.STDOUT, timeout=timeout)
    if result.returncode:
        raise RuntimeError('Command failed ({}): {}; see {}'.format(result.returncode, command[0], log_path))


def execute_stage(name, command, cwd, env, record, status_path):
    stage = {'name': name, 'command': [str(part) for part in command],
             'cwd': str(cwd), 'state': 'running', 'started_utc': utc_now()}
    record['state'] = 'running'
    record['active_stage'] = name
    record['stages'].append(stage)
    write_json(status_path, record)
    started = time.monotonic()
    try:
        call_command(command, cwd, env, status_path.parent / (name + '.launcher.log'))
    except Exception as error:
        stage.update(state='failed', error=str(error), finished_utc=utc_now(),
                     wall_seconds=time.monotonic() - started)
        record.update(state='failed', error=str(error))
        write_json(status_path, record)
        raise
    stage.update(state='complete', finished_utc=utc_now(), wall_seconds=time.monotonic() - started)
    write_json(status_path, record)


def run_plan(exe, initial_input, output, hostfile, ranks, samples, protocol=None, restart_inputs=None,
             optimizer_only=False):
    protocol = protocol_config(protocol)
    plan = []
    if bool(restart_inputs) != bool(protocol['start_step']):
        raise ValueError('A continuation offset requires validated restart inputs')
    inputs = restart_inputs or {method: initial_input for method in methods(protocol)}
    phases = [(method, method, inputs[method], protocol['steps'], protocol['seed'])
              for method in methods(protocol)]
    if not optimizer_only:
        if restart_inputs:
            phases += [('eval_' + method + '_initial', 'energy', inputs[method], 0, protocol['evaluation_seed'])
                       for method in methods(protocol)]
        else:
            phases += [('eval_initial', 'energy', initial_input, 0, protocol['evaluation_seed'])]
        phases += [('eval_' + method + '_final', 'energy', output / method / checkpoint(method, protocol['steps']),
                    0, protocol['evaluation_seed']) for method in methods(protocol)]
    for name, method, source, steps, seed in phases:
        command = [sys.executable, str(ROOT / 'tools' / 'run.py'), '--exe', str(exe),
                   '--method', method, '--out', str(output / name),
                   '--ranks', str(ranks), '--samples', str(samples), '--steps', str(steps),
                   '--seed', str(seed), '--hostfile', str(hostfile),
                   '--mpirun', MPI_LAUNCHER, '--mpi-btl', MPI_BTL]
        if optimizer_only:
            command += ['--bind-to', 'core']
        # Preserve run.py's full CU provenance for all three initial-state runs.
        # Only the two optimized endpoint states override the matching-D catalog.
        if restart_inputs or name in ('eval_sr_final', 'eval_gradient_final'):
            command += ['--input', str(source)]
        plan.append({'name': name, 'method': method, 'input': str(source), 'steps': steps,
                     'seed': seed, 'command': command})
    return plan


def load_runner():
    spec = importlib.util.spec_from_file_location('_pbs_pbc_runner', ROOT / 'tools' / 'run.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def prepare_build(output, env, record, status_path, protocol=None):
    protocol = protocol_config(protocol)
    # Both the copied TNSP archive and every application object are new for this job.
    scratch = output / 'toolchain-work'
    scratch.mkdir()
    link_dir = output / 'toolchain'
    if protocol['lattice_size'] >= 16 and native_mkl_available():
        env.setdefault('BLAS_BACKEND', 'mkl-sequential')
    # Select only the required quadmath from GCC 4.9 via job-local links. Adding
    # its whole lib64 directory also exposes an incompatible old libstdc++.
    env['LD_LIBRARY_PATH'] = ':'.join((str(link_dir), '/home/apps/anaconda3/lib',
        '/home/apps/anaconda3/x86_64-conda-linux-gnu/lib'))
    commands = (
        ('toolchain_links', [sys.executable, str(ROOT / 'tools' / 'cluster_toolchain.py'),
                             '--directory', str(link_dir)], ROOT),
        ('python_version', [sys.executable, '--version'], ROOT),
        ('compiler_version', ['mpif90', '--version'], ROOT),
        ('mpi_version', [MPI_LAUNCHER, '--version'], ROOT),
        ('plotting_version', [sys.executable, '-c',
                              'import matplotlib; print(matplotlib.__version__)'], ROOT),
        ('compiler_link_info', ['mpif90', '--showme'], ROOT),
        ('tensor_library', [sys.executable, str(ROOT / 'tools' / 'prepare_tensor_library.py')], scratch),
    )
    for name, command, cwd in commands:
        execute_stage(name, command, cwd, env, record, status_path)
    shape = geometry(protocol['lattice_size'])
    build = output / 'build' / ('l{}-b{}-d8-dc{}-release'.format(shape['L'], shape['BASE'], protocol['dc']))
    tnsp = scratch / 'build' / 'tnsp-compat'
    command = ['make', '-j', str(min(4, record['allocation']['ranks'])),
               'L=' + str(shape['L']), 'BASE=' + str(shape['BASE']), 'D=8', 'DC=' + str(protocol['dc']), 'MODE=release', 'FC=mpif90',
               'PYTHON=' + sys.executable, 'BUILD=' + str(build),
               'TNSP_DIR=' + str(tnsp), 'COMPAT_LIB_DIR=' + str(link_dir), 'all', 'runtime-probe']
    execute_stage('build', command, ROOT, env, record, status_path)
    exe = build / 'pbc_opt'
    execute_stage('runtime_libraries', ['ldd', str(exe)], ROOT, env, record, status_path)
    text = (output / 'runtime_libraries.launcher.log').read_text(encoding='utf-8')
    if 'not found' in text:
        raise RuntimeError('The newly built executable has unresolved runtime libraries')
    return exe


def probe_rank_hosts(allocation, hostfile, output, env, record, status_path, exe):
    # hostname alone never calls MPI_Init or BLAS and cannot detect runtime failures.
    command = load_runner().mpi_command(exe.with_name('test_mpi_runtime'), allocation['ranks'],
                                        hostfile, env, MPI_LAUNCHER, MPI_BTL)
    command.append(str(allocation['ranks']))
    command.append(env.get('PBC_SR_STEP', '0.02'))
    record['active_stage'] = 'rank_host_probe'
    record['mpi_runtime_command'] = command
    write_json(status_path, record)
    result = subprocess.run(command, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, universal_newlines=True, timeout=180)
    (output / 'rank_hosts.stdout').write_text(result.stdout, encoding='utf-8')
    (output / 'rank_hosts.stderr').write_text(result.stderr, encoding='utf-8')
    rows = [re.fullmatch(r'MPI_RUNTIME rank=(\d+) host=([^ ]+) blas_threads=(\d+) sum=(\d+) failures=(\d+)', line)
            for line in result.stdout.splitlines() if line.startswith('MPI_RUNTIME rank=')]
    if any(row is None for row in rows):
        raise RuntimeError('Malformed MPI runtime probe output; see rank_hosts files')
    ranks = allocation['ranks']
    if (result.returncode or len(rows) != ranks or
            sorted(int(row[1]) for row in rows) != list(range(ranks)) or
            any(int(row[3]) != 1 or int(row[4]) != ranks*(ranks+1)//2 or int(row[5]) != 0 for row in rows)):
        raise RuntimeError('MPI/BLAS runtime probe failed; see rank_hosts files')
    hosts = [row[2] for row in rows]
    wanted = Counter(short_host(host) for host in allocation['hosts'])
    if Counter(short_host(host) for host in hosts) != wanted:
        raise RuntimeError('MPI rank hostnames do not match the allocated PBS slots; see rank_hosts files')
    if any(management_host(host) for host in hosts):
        raise RuntimeError('MPI rank launched on a forbidden management host')
    record['rank_hosts'] = hosts
    write_json(status_path, record)


def finalize_run(output, protocol, optimizer_only, env, record, status_path):
    if optimizer_only:
        from tools.step_throughput import summarize
        write_json(output / 'throughput.json', {method: summarize(output / method) for method in methods(protocol)})
    else:
        execute_stage('report', [sys.executable, str(ROOT / 'tools' / 'plot_pbs_comparison.py'),
                                 '--root', str(output), '--protocol', str(output / 'protocol.json')],
                      ROOT, env, record, status_path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare-only', action='store_true',
                        help='Build, inspect libraries and verify MPI rank hosts; do not sample')
    parser.add_argument('--resume-root', type=Path, help='Validated parent experiment whose endpoint tensors are continued')
    parser.add_argument('--energy-history', type=Path, help='Manifest of past checkpoints to remeasure at the new cutoff')
    add_arguments(parser)
    args = parser.parse_args(argv)
    if args.optimizer_only and args.energy_history:
        parser.error('--energy-history requires the independent evaluation stages')
    # No directories, subprocesses, compilers or simulations before this guard.
    try:
        allocation = validate_allocation()
        protocol = protocol_config({key: getattr(args, key) for key in DEFAULT})
        if bool(args.resume_root) != bool(protocol['start_step']):
            raise ValueError('--resume-root and positive --start-step are required together')
        local_samples, global_samples = sample_budget(allocation['ranks'], protocol['min_samples'])
    except (ValueError, OSError) as error:
        print('PBS allocation rejected: ' + str(error), file=sys.stderr)
        return 2
    safe_id = re.sub(r'[^A-Za-z0-9_.-]', '_', allocation['job_id'])
    suffix = '-prepare' if args.prepare_only else ''
    output = ROOT / 'results' / ('pbs-d8dc{}-n{}-'.format(protocol['dc'], protocol['min_samples']) + safe_id + suffix)
    output.mkdir(parents=True, exist_ok=False)
    hostfile = output / 'allocated_nodes'
    shutil.copyfile(allocation['nodefile'], hostfile)
    env = run_environment(os.environ, protocol)
    if args.optimizer_only:
        env['PBC_STEP_TIMING'] = 'true'
    write_json(output / 'protocol.json', protocol)
    record = {'schema_version': 1, 'state': 'preparing', 'started_utc': utc_now(),
              'prepare_only': args.prepare_only, 'allocation': allocation,
              'samples_per_rank': local_samples, 'global_samples_per_state': global_samples,
              'updates_per_optimizer': protocol['steps'], 'protocol': protocol, 'stages': [],
              'allocated_nodefile_sha256': file_sha256(hostfile),
              'make_include': {'path': str(Path.home() / 'make.inc'),
                               'sha256': (file_sha256(Path.home() / 'make.inc')
                                          if (Path.home() / 'make.inc').is_file() else None)},
              'source_sha256': {str(path.relative_to(ROOT)): file_sha256(path)
                                for path in sorted(list(ROOT.glob('*.f90')) +
                                                   list((ROOT / 'tools').glob('*.py')) + [ROOT / 'makefile'])},
              'settings': {key: value for key, value in env.items() if key.startswith('PBC_')},
              'pbs_environment': {key: value for key, value in os.environ.items()
                                  if key.startswith('PBS_') and key != 'PBS_JOBCOOKIE'}}
    status_path = output / 'status.json'
    write_json(status_path, record)
    print(str(output), flush=True)
    try:
        exe = prepare_build(output, env, record, status_path, protocol)
        runner = load_runner()
        config = runner.read_build_config(exe)
        expected = dict(geometry(protocol['lattice_size']), D=8, DC=protocol['dc'])
        if any(config.get(key) != value for key, value in expected.items()):
            raise ValueError('Compiled metadata does not match the requested physical configuration')
        record['build'] = config
        record['runtime_environment'] = {key: env.get(key, '') for key in
                                       ('PATH', 'LD_LIBRARY_PATH', 'OMP_NUM_THREADS',
                                        'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')}
        probe_rank_hosts(allocation, hostfile, output, env, record, status_path, exe)
        if not args.prepare_only:
            restart_inputs = prepare_restart(args.resume_root, output, protocol, build=config) if args.resume_root else None
            initial_input = None
            if not restart_inputs:
                initial_input, provenance, _ = runner.resolve_initial_input(exe)
                record['initial_state'] = provenance
                record['initial_input'] = str(initial_input)
                record['initial_input_sha256'] = file_sha256(initial_input)
            plan = run_plan(exe, initial_input, output, hostfile, allocation['ranks'], local_samples, protocol,
                            restart_inputs, args.optimizer_only)
            if args.energy_history:
                from tools.energy_history import history_plan, record_stage
                plan = history_plan(plan, args.energy_history, output, protocol)
            record['run_plan'] = plan
            write_json(status_path, record)
            for stage in plan:
                execute_stage(stage['name'], stage['command'], ROOT, env, record, status_path)
                manifest = json.loads((output / stage['name'] / 'run.json').read_text(encoding='utf-8'))
                if manifest.get('returncode') != 0:
                    raise RuntimeError('Run did not record success: ' + stage['name'])
                if manifest.get('input_sha256') != file_sha256(stage['input']):
                    raise RuntimeError('Run input hash mismatch: ' + stage['name'])
                if args.energy_history:
                    record_stage(output, stage, protocol)
            finalize_run(output, protocol, args.optimizer_only, env, record, status_path)
        record.update(state='complete', finished_utc=utc_now(), active_stage=None)
        write_json(status_path, record)
    except Exception as error:
        record.update(state='failed', finished_utc=utc_now(), error=str(error))
        write_json(status_path, record)
        print(str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

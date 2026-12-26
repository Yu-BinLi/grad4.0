#!/usr/bin/env python3
"""Check real automatic/explicit CU launchers with two one-step SR runs."""
import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def file_record(path):
    path = Path(path).resolve(strict=True)
    return {'path': str(path), 'sha256': sha256(path)}


def load_tool(repo, name):
    spec = importlib.util.spec_from_file_location('_cu_launch_check_' + name, repo / 'tools' / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def execute(command, repo, env, log):
    result = subprocess.run(command, cwd=str(repo), env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, universal_newlines=True)
    log.write_text(result.stdout, encoding='utf-8')
    require(result.returncode == 0, 'Launch exited {0}; see {1}'.format(result.returncode, log))
    return result.stdout


def validate_run(directory, kind, steps, ranks, exe, config):
    directory = Path(directory).resolve(strict=True)
    manifest_path = directory / 'run.json'
    record = json.loads(manifest_path.read_text(encoding='utf-8'))
    require(record.get('returncode') == 0, 'Nonzero run.json returncode: ' + str(directory))
    require(record['initial_state']['kind'] == kind, 'Wrong input kind: ' + str(directory))
    require(Path(record['executable']).resolve() == exe, 'Wrong executable in run.json')
    require(record['executable_sha256'] == config['executable_sha256'] == sha256(exe), 'Executable hash mismatch')
    require(record['build']['D'] == 2 and record['build']['lattice_size'] == 4, 'Wrong physical build')
    require(record['build']['build_metadata_sha256'] == config['build_metadata_sha256'], 'Build metadata changed')
    settings = record['settings']
    for key, value in {'PBC_METHOD': 'sr', 'PBC_STEPS': str(steps), 'PBC_SAMPLES': '8',
                       'PBC_SEED': '1731', 'PBC_THERMAL_SWEEPS': '2', 'PBC_J2': '0.5'}.items():
        require(settings.get(key) == value, 'Wrong run setting ' + key)
    require(all(record['threads'].get(key) == '1' for key in
                ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')), 'BLAS/OpenMP threads are not one')
    require(record['command'][record['command'].index('-n') + 1] == str(ranks), 'Wrong MPI rank count')
    native = Path(record['input']).resolve(strict=True)
    require(record['input_sha256'] == sha256(native), 'Native input hash mismatch')
    provenance = record['initial_state']
    if kind == 'cluster_update':
        conversion = provenance['conversion']
        source = Path(conversion['source_path']).resolve(strict=True)
        require(conversion['source_sha256'] == provenance['catalog_entry']['sha256'] == sha256(source),
                'CU source hash mismatch')
        require(conversion['source_D'] == conversion['target_D'] == 2, 'CU input D mismatch')
        require(conversion['lattice_size'] == 4 and conversion['J2_over_J1'] == 0.5, 'CU lattice/coupling mismatch')
        require(Path(conversion['output_path']).resolve() == native, 'Wrong converted input path')
        require(conversion['output_sha256'] == record['input_sha256'], 'CU output hash mismatch')
        require(provenance['metadata_sha256'] == sha256(provenance['metadata_path']), 'CU metadata hash mismatch')
        require(provenance['catalog_sha256'] == sha256(provenance['catalog_path']), 'CU catalog hash mismatch')
    else:
        require(Path(provenance['source_path']).resolve() == native, 'Explicit source path mismatch')
        require(provenance['source_sha256'] == record['input_sha256'], 'Explicit source hash mismatch')
    outputs = {name: file_record(directory / name) for name in
               (['SR_E.dat'] + ['Tensor_SR{0}.dat'.format(index) for index in range(steps + 1)])}
    return record, {'directory': str(directory), 'run_json': file_record(manifest_path),
                    'log': file_record(directory / 'log'), 'kind': kind, 'returncode': 0, 'outputs': outputs}


def native_values(path, parser):
    text = Path(path).read_text(encoding='ascii')
    # CU exports are Dynamic; the native checkpoint writer emits Static with
    # the same readable numeric/dimension layout. Adapt only the type header.
    text = text.replace('Static class Tensor,data type is:', 'Dynamic class Tensor,data type is:')
    records = parser.parse_tensor_records(text, 2)
    require(len(records) == 16, 'Expected sixteen native tensor records: ' + str(path))
    tensors = {}
    for record in records:
        require(record['site'] not in tensors, 'Duplicate tensor coordinate')
        values = {}
        for index, token in enumerate(record['numeric_text'].split()):
            remaining, indices = index, {}
            for axis, length in zip(record['axes'], record['dimensions']):
                indices[axis] = remaining % length
                remaining //= length
            key = tuple(indices[axis] for axis in ('phy', 'l', 'r', 'u', 'd'))
            values[key] = float(token.replace('D', 'e').replace('d', 'e'))
        tensors[record['site']] = values
    require(set(tensors) == {(i, j) for j in range(1, 5) for i in range(1, 5)}, 'Wrong native coordinates')
    return tensors


def check_initial_values(native, checkpoint, parser):
    expected, actual = native_values(native, parser), native_values(checkpoint, parser)
    maximum = 0.0
    for site, values in expected.items():
        require(set(values) == set(actual[site]), 'Initial checkpoint index mismatch')
        scale = max(abs(value) for value in values.values())
        for index, value in values.items():
            difference = abs(actual[site][index] - value)
            require(difference <= 5e-14 * scale, 'Initial checkpoint numeric mismatch at ' + str((site, index)))
            if scale:
                maximum = max(maximum, difference / scale)
    return {'pass': True, 'tensor_count': 16, 'value_count': 512,
            'max_site_scaled_difference': maximum, 'comparison': 'semantic axes; no physics rerun'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', required=True, type=Path)
    parser.add_argument('--ranks', type=int, default=2)
    args = parser.parse_args()
    require(args.ranks > 0, '--ranks must be positive')
    repo = Path(__file__).resolve().parents[1]
    build = args.build.resolve(strict=True)
    exe = (build / 'pbc_opt').resolve(strict=True)
    run_tool = load_tool(repo, 'run')
    config = run_tool.read_build_config(exe)
    require(config['D'] == 2 and config['lattice_size'] == 4 and config['BASE'] == 2,
            'This integration check requires a physical 4x4,D=2 build')
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    root = repo / 'results' / ('cu-launch-check-' + stamp)
    root.mkdir(parents=True, exist_ok=False)
    evidence = {'pass': False, 'directory': str(root), 'ranks': args.ranks,
                'executable': file_record(exe), 'build_metadata': file_record(config['build_metadata_path']),
                'flags': file_record(config['flags_path']), 'runs': {}}
    try:
        env = {key: value for key, value in os.environ.items() if not key.startswith('PBC_')}
        for key in ('PBS_NODEFILE', 'PBS_O_WORKDIR'):
            env.pop(key, None)
        env.update(PBC_THERMAL_SWEEPS='2', PBC_J2='0.5', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                   MKL_NUM_THREADS='1', OMPI_MCA_btl='self,tcp', OMPI_MCA_pml='ob1')
        evidence['mpi_environment'] = {'OMPI_MCA_btl': 'self,tcp', 'OMPI_MCA_pml': 'ob1'}
        common = [sys.executable, str(repo / 'tools' / 'run.py'), '--exe', str(exe), '--method', 'sr',
                  '--ranks', str(args.ranks), '--steps', '1', '--samples', '8', '--seed', '1731']
        automatic = root / 'automatic'
        execute(common + ['--out', str(automatic)], repo, env, root / 'automatic-launch.log')
        auto, evidence['runs']['automatic'] = validate_run(automatic, 'cluster_update', 1, args.ranks, exe, config)
        native = Path(auto['input']).resolve(strict=True)
        explicit = root / 'explicit'
        execute(common + ['--input', str(native), '--out', str(explicit)], repo, env, root / 'explicit-launch.log')
        manual, evidence['runs']['explicit'] = validate_run(explicit, 'explicit_file', 1, args.ranks, exe, config)
        require(manual['input_sha256'] == auto['input_sha256'], 'Automatic/explicit inputs differ')
        equality = {}
        for name in ('SR_E.dat', 'Tensor_SR0.dat', 'Tensor_SR1.dat'):
            require((automatic / name).read_bytes() == (explicit / name).read_bytes(), 'Byte mismatch: ' + name)
            equality[name] = {'pass': True, 'sha256': sha256(automatic / name)}
        evidence['byte_equality'] = equality
        evidence['initial_numeric_state'] = check_initial_values(native, automatic / 'Tensor_SR0.dat',
                                                                 load_tool(repo, 'prepare_cluster_input'))
        provenance = auto['initial_state']
        evidence['initial_state'] = {'kind': 'cluster_update', 'input': file_record(native),
            'source': file_record(provenance['conversion']['source_path']),
            'metadata': file_record(provenance['metadata_path']), 'catalog': file_record(provenance['catalog_path'])}
        shell_env = dict(env, PBC_BUILD=str(build), PBC_RANKS=str(args.ranks), PBC_STEPS='0',
                         PBC_SAMPLES='8', PBC_SEED='1731', PBC_METHOD='sr')
        stdout = execute(['bash', str(repo / 'test.sh')], repo, shell_env, root / 'test-sh-launch.log')
        shell_directory = None
        for line in reversed(stdout.splitlines()):
            candidate = Path(line.strip())
            if not candidate.is_absolute():
                candidate = repo / candidate
            if (candidate / 'run.json').is_file():
                shell_directory = candidate
                break
        require(shell_directory is not None, 'test.sh did not print a result directory with run.json')
        shell, evidence['runs']['test_sh'] = validate_run(shell_directory, 'cluster_update', 0, args.ranks, exe, config)
        require(shell['input_sha256'] == auto['input_sha256'], 'test.sh selected a different CU input')
        evidence['test_sh'] = file_record(repo / 'test.sh')
        evidence['pass'] = True
    except (AssertionError, OSError, ValueError, KeyError) as error:
        evidence['error'] = str(error)
    evidence_path = root / 'evidence.json'
    evidence['evidence_path'] = str(evidence_path)
    evidence_path.write_text(json.dumps(evidence, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
    print(json.dumps(evidence, sort_keys=True, ensure_ascii=False))
    return 0 if evidence['pass'] else 1


if __name__ == '__main__':
    raise SystemExit(main())

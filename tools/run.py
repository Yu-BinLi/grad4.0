#!/usr/bin/env python3
"""Launch in a new result directory, resolving CU inputs from compiled dimensions."""
import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


DEFAULT_CU_CATALOG = Path(__file__).resolve().parents[1] / 'inputs' / 'cluster_update' / 'catalog.json'


def file_sha256(path):
    checksum = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            checksum.update(block)
    return checksum.hexdigest()


def read_build_config(exe):
    """Read make's flags beside the binary; never execute the binary to query it."""
    exe = Path(exe).resolve(strict=True)
    flags = exe.with_name('flags.txt')
    if not flags.is_file():
        raise ValueError('CU input selection requires compiled flags beside the executable: ' + str(flags))
    config = _load_tool('write_build_metadata').parse_flags(flags)
    metadata = Path(str(exe) + '.build.json')
    if not metadata.is_file():
        raise ValueError('Missing post-link build metadata; run make all for this build: ' + str(metadata))
    record = json.loads(metadata.read_text(encoding='utf-8'))
    if not isinstance(record, dict) or record.get('schema_version') != 1:
        raise ValueError('Invalid post-link build metadata: ' + str(metadata))
    expected = dict(config, executable_path=str(exe), executable_sha256=file_sha256(exe),
                    flags_path=str(flags), flags_sha256=file_sha256(flags))
    for key, value in expected.items():
        if record.get(key) != value:
            raise ValueError('Post-link build metadata mismatch for ' + key + ': ' + str(metadata))
    if config['D'] < 2 or config['L'] < 1 or config['BASE'] < 1:
        raise ValueError('CU inputs require compiled D>=2, L>=1 and BASE>=1')
    config['lattice_size'] = (2 ** (config['L'] - 1)) * config['BASE']
    if config['lattice_size'] < 4 or config['lattice_size'] % 2:
        raise ValueError('CU input tiling requires an even physical lattice size of at least 4')
    config['flags_path'] = str(flags)
    config['flags_sha256'] = file_sha256(flags)
    config['build_metadata_path'] = str(metadata)
    config['build_metadata_sha256'] = file_sha256(metadata)
    config['executable_sha256'] = expected['executable_sha256']
    return config


def _load_tool(name):
    # Load this checkout's sibling tool independently of the working directory.
    spec = importlib.util.spec_from_file_location('_pbc_' + name, Path(__file__).with_name(name + '.py'))
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _prepare_input(source, D, size, output, source_hash):
    return _load_tool('prepare_cluster_input').prepare_input(source, D, size, output, expected_sha256=source_hash)


def _validate_cache(output, source, source_hash, D, size, coupling):
    metadata = Path(str(output) + '.metadata.json')
    if not output.is_file() or not metadata.is_file():
        raise ValueError('Prepared input cache is incomplete: ' + str(output) + ' and ' + str(metadata))
    try:
        record = json.loads(metadata.read_text(encoding='utf-8'))
    except (ValueError, OSError) as error:
        raise ValueError('Cannot read prepared input cache metadata ' + str(metadata) + ': ' + str(error))
    if not isinstance(record, dict):
        raise ValueError('Prepared input cache metadata must be an object: ' + str(metadata))
    expected = {
        'source_D': D, 'target_D': D, 'source_sha256': source_hash,
        'source_size': source.stat().st_size, 'source_path': str(source),
        'lattice_size': size, 'output_path': str(output),
        'output_size': output.stat().st_size, 'J2_over_J1': coupling,
    }
    for key, value in expected.items():
        if record.get(key) != value:
            raise ValueError('Prepared input cache metadata mismatch for ' + key + ': ' + str(metadata))
    if record.get('output_sha256') != file_sha256(output):
        raise ValueError('Prepared input cache output SHA256 mismatch: ' + str(output))
    return record, metadata


def resolve_initial_input(exe, explicit_input=None, catalog_path=None):
    """Return (canonical input, provenance, compiled config) before creating results."""
    if explicit_input is not None:
        source = Path(explicit_input).resolve(strict=True)
        if not source.is_file():
            raise ValueError('Explicit input is not a file: ' + str(source))
        config = None
        if Path(exe).resolve().with_name('flags.txt').is_file():
            try:
                config = read_build_config(exe)
            except ValueError:
                pass  # Explicit inputs remain usable with legacy executables/configurations.
        return source, {
            'kind': 'explicit_file', 'source_path': str(source),
            'source_sha256': file_sha256(source), 'source_size': source.stat().st_size,
        }, config

    config = read_build_config(exe)
    D, size = config['D'], config['lattice_size']
    catalog_path = Path(catalog_path or DEFAULT_CU_CATALOG).resolve(strict=True)
    catalog = json.loads(catalog_path.read_text(encoding='utf-8'))
    if not isinstance(catalog, dict) or catalog.get('coupling_ratio') != 0.5:
        raise ValueError('CU catalog must identify coupling_ratio=0.5: ' + str(catalog_path))
    sources = catalog.get('sources')
    if not isinstance(sources, list) or any(not isinstance(entry, dict) for entry in sources):
        raise ValueError('CU catalog sources must be a list of source records: ' + str(catalog_path))
    matches = [entry for entry in sources if type(entry.get('D')) is int and entry['D'] == D]
    if len(matches) != 1:
        raise ValueError('CU catalog needs exactly one source for compiled D=' + str(D))
    entry = matches[0]
    source_name, expected_hash = entry.get('source'), entry.get('sha256')
    if not isinstance(source_name, str) or not Path(source_name).is_absolute():
        raise ValueError('CU catalog source must be an absolute path for D=' + str(D))
    if not isinstance(expected_hash, str) or re.fullmatch(r'[0-9a-fA-F]{64}', expected_hash) is None:
        raise ValueError('CU catalog source SHA256 is invalid for D=' + str(D))
    source = Path(source_name).resolve(strict=True)
    expected_hash = expected_hash.lower()
    if not source.is_file() or file_sha256(source) != expected_hash:
        raise ValueError('CU source SHA256 mismatch for D=' + str(D) + ': ' + str(source))
    generated = catalog_path.parent / 'generated'
    if generated.is_symlink():
        raise ValueError('Prepared input cache directory must not be a symlink: ' + str(generated))
    output = (generated /
              ('D{0}_L{1}_{2}.dat'.format(D, size, expected_hash[:12]))).absolute()
    metadata = Path(str(output) + '.metadata.json')
    if output.is_symlink() or metadata.is_symlink():
        raise ValueError('Prepared input cache must not contain output or metadata symlinks: ' + str(output))
    if not output.exists() and not metadata.exists():
        _prepare_input(source, D, size, output, expected_hash)
    record, metadata = _validate_cache(output, source, expected_hash, D, size, catalog['coupling_ratio'])
    provenance = {
        'kind': 'cluster_update', 'catalog_path': str(catalog_path),
        'catalog_sha256': file_sha256(catalog_path), 'catalog_coupling_ratio': catalog['coupling_ratio'],
        'catalog_entry': entry, 'conversion': record,
        'metadata_path': str(metadata), 'metadata_sha256': file_sha256(metadata),
    }
    return output, provenance, config


def mpi_command(exe, ranks, hostfile, env, mpirun='mpirun', btl=None, bind_to='none'):
    """Export rank settings explicitly, including after remote SSH startup files."""
    command = [str(mpirun), '--bind-to', bind_to, '-n', str(ranks)]
    if hostfile:
        command += ['--hostfile', str(hostfile)]
    if btl:
        command += ['--mca', 'btl', btl, '--mca', 'pml', 'ob1']
    names = {'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'LD_LIBRARY_PATH'}
    names.update(key for key in env if key.startswith('PBC_'))
    for key in sorted(names.intersection(env)):
        command += ['-x', key + '=' + env[key]]
    command.append(str(exe))
    return command


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', required=True, type=Path)
    parser.add_argument('--input', type=Path, help='Explicit input; otherwise use the CU catalog for the compiled D')
    parser.add_argument('--method', choices=('sr', 'gradient', 'energy'), default='sr')
    parser.add_argument('--ranks', type=int, default=1)
    parser.add_argument('--hostfile', type=Path)
    parser.add_argument('--mpirun', default='mpirun', help='MPI launcher path, bypassing site wrappers when required')
    parser.add_argument('--bind-to', choices=('none', 'core'), default='none')
    parser.add_argument('--mpi-btl', help='Explicit Open MPI BTL components')
    parser.add_argument('--out', type=Path)
    parser.add_argument('--steps', type=int, default=100)
    parser.add_argument('--samples', type=int, default=100)
    parser.add_argument('--seed', type=int, default=1729)
    args = parser.parse_args(argv)
    if args.ranks < 1 or args.samples < 1 or args.steps < 0:
        parser.error('ranks and samples must be positive; steps must be nonnegative')
    try:
        exe = args.exe.resolve(strict=True)
        source, provenance, config = resolve_initial_input(exe, args.input)
        exe_hash, input_hash = file_sha256(exe), file_sha256(source)
        hostfile = args.hostfile.resolve(strict=True) if args.hostfile else None
    except (OSError, ValueError) as error:
        parser.error(str(error))
    out = (args.out or Path('results') / datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')).resolve()
    out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ)
    env.update(PBC_INPUT=str(source), PBC_METHOD=args.method, PBC_STEPS=str(args.steps),
               PBC_SAMPLES=str(args.samples), PBC_SEED=str(args.seed))
    for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
        env[key] = '1'
    command = mpi_command(exe, args.ranks, hostfile, env, args.mpirun, args.mpi_btl, args.bind_to)
    manifest = {
        'input': str(source), 'input_sha256': input_hash, 'initial_state': provenance, 'build': config,
        'executable': str(exe), 'executable_sha256': exe_hash, 'command': command,
        'settings': {key: value for key, value in env.items() if key.startswith('PBC_')},
        'threads': {key: env[key] for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS')},
    }
    manifest_path = out / 'run.json'
    manifest_path.write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    with (out / 'log').open('x', encoding='utf-8') as log:
        started = time.perf_counter()
        try:
            result = subprocess.run(command, cwd=out, env=env, stdout=log, stderr=subprocess.STDOUT)
            returncode = result.returncode
        except OSError as error:
            returncode = 127
            manifest['launch_error'] = str(error)
            log.write(str(error) + '\n')
    manifest['wall_seconds'] = time.perf_counter() - started
    manifest['returncode'] = returncode
    manifest_path.write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    print(out)
    return returncode


if __name__ == '__main__':
    raise SystemExit(main())

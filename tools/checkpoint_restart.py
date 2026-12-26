"""Snapshot a completed optimizer update independently of its parent job status.

Only tensor state is resumed. Each MPI rank starts a fresh, initially thermalized
chain; no RNG or within-measurement progress is claimed to be recoverable.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def validate_snapshot(folder, protocol=None, build=None):
    from tools.pbc_protocol import methods, protocol_config
    from tools.prepare_cluster_input import parse_tensor_records
    from tools.plot_pbs_comparison import SR_FIELDS, GRAD_FIELDS, table, require, number, close
    folder = Path(folder)
    record = json.loads((folder / 'checkpoint_restart.json').read_text())
    method = record.get('method', 'sr')
    require(method in ('sr', 'gradient') and record['kind'] == method + '_checkpoint_only', 'Unsupported checkpoint origin')
    expected_files = {'parent_protocol.json', 'parent_run.json', 'parent_diagnostics.dat', 'checkpoint.dat'}
    require(set(record['sha256']) == expected_files, 'Checkpoint evidence file set mismatch')
    for name, checksum in record['sha256'].items():
        require(sha(folder / name) == checksum, 'Checkpoint evidence hash mismatch: ' + name)
    previous = protocol_config(json.loads((folder / 'parent_protocol.json').read_text()))
    run = json.loads((folder / 'parent_run.json').read_text())
    config, settings = run['build'], run['settings']
    state = record['local_state']
    require(type(state) is int and 1 <= state <= previous['steps'], 'Invalid completed update index')
    require(record['global_state'] == previous['start_step'] + state, 'Checkpoint global offset mismatch')
    require(config['lattice_size'] == previous['lattice_size'] and config['DC'] == previous['dc'] and config['D'] >= 2,
            'Parent build/geometry mismatch')
    require(settings['PBC_METHOD'] == method and method in methods(previous), 'Parent method mismatch')
    require(number(settings['PBC_J2']) == .5, 'Parent coupling mismatch')
    if method == 'sr':
        require(settings['PBC_SR_ENERGY'] == 'total' and close(number(settings['PBC_SR_SHIFT']), .001), 'Parent SR convention mismatch')
        require(close(number(settings['PBC_SR_STEP']), previous['sr_step']), 'Parent alpha mismatch')
    rows = table(folder / 'parent_diagnostics.dat', SR_FIELDS if method == 'sr' else GRAD_FIELDS)
    require([row['state'] for row in rows] == list(range(state)), 'Missing completed-update diagnostics')
    for row in rows:
        if method == 'gradient':
            power = max(0, row['state'] + 1 - int(settings['PBC_GRAD_DECAY_START']))
            eta = max(number(settings['PBC_GRAD_MIN_STEP']), number(settings['PBC_GRAD_STEP']) * number(settings['PBC_GRAD_DECAY'])**power)
            require(close(row['eta'], eta) and row['seed'] == int(settings['PBC_SEED']) == previous['seed'], 'Parent gradient schedule/seed mismatch')
            require(row['ess'] > 0 and row['sem_block'] >= 0 and row['variance'] >= 0, 'Parent gradient statistics invalid')
            continue
        tolerance = max(number(settings['PBC_SR_ATOL']), number(settings['PBC_SR_RTOL']) * row['rhs_norm'])
        require(row['stats_status'] == 0 and row['cg_status'] in (0, 1), 'Parent SR update did not succeed')
        require(0 <= row['true_residual'] <= tolerance, 'Parent SR residual exceeds tolerance')
        require(close(row['eta'], previous['sr_step']) and close(row['force_scale'], config['lattice_size']**2),
                'Parent update scaling mismatch')
    text = (folder / 'checkpoint.dat').read_text().replace('Static class Tensor,data type is:',
                                                          'Dynamic class Tensor,data type is:')
    tensors = parse_tensor_records(text, config['D'])
    size = config['lattice_size']
    require([row['site'] for row in tensors] == [(i, j) for j in range(1, size+1) for i in range(1, size+1)],
            'Checkpoint tensor count/order mismatch')
    target_dc = record.get('target_dc', previous['dc'])
    require(type(target_dc) is int and target_dc > 0, 'Invalid target cutoff')
    if protocol is not None:
        require(protocol['optimizer'] == method, 'Continuation optimizer differs from snapshot')
        require(protocol['start_step'] == record['global_state'], 'Continuation offset differs from saved update')
        require(protocol['dc'] == target_dc, 'Continuation cutoff differs from snapshot target')
        for key in ('lattice_size', 'sr_step'):
            require(protocol[key] == previous[key], 'Continuation changes parent ' + key)
    if build is not None:
        require(all(build[key] == config[key] for key in ('lattice_size', 'D')) and build['DC'] == target_dc, 'Restart build mismatch')
    return record


def snapshot(parent, output, state, method='sr', target_dc=None):
    from tools.pbc_protocol import checkpoint
    parent, output = Path(parent), Path(output)
    if method not in ('sr', 'gradient'):
        raise ValueError('Unknown optimizer')
    tensor = Path(method) / checkpoint(method, state)
    # Refuse overwrites and retain byte-for-byte checkpoint/manifest evidence.
    output.mkdir(parents=True, exist_ok=False)
    for source, target in [('protocol.json', 'parent_protocol.json'), (Path(method)/'run.json', 'parent_run.json'),
                           (tensor, 'checkpoint.dat')]:
        shutil.copyfile(parent / source, output / target)
    lines = (parent / method / ('SR_diagnostics.dat' if method == 'sr' else 'gradient_diagnostics.dat')).read_text().splitlines()
    retained = [line for line in lines if line.strip() and
                (line.lstrip().startswith('#') or int(line.split()[0]) < state)]
    (output / 'parent_diagnostics.dat').write_text('\n'.join(retained) + '\n')
    protocol = json.loads((output / 'parent_protocol.json').read_text())
    files = ['parent_protocol.json', 'parent_run.json', 'parent_diagnostics.dat', 'checkpoint.dat']
    record = {'kind': method + '_checkpoint_only', 'method': method, 'parent_root': str(parent.resolve()), 'local_state': state,
              'global_state': protocol['start_step'] + state, 'chains_restarted': True,
              'sha256': {name: sha(output / name) for name in files}}
    if target_dc is not None:
        record['target_dc'] = target_dc
    (output / 'checkpoint_restart.json').write_text(json.dumps(record, indent=2) + '\n')
    validate_snapshot(output)
    if sha(parent / tensor) != record['sha256']['checkpoint.dat']:
        raise ValueError('Parent checkpoint changed while snapshotting')
    return record


def prepare_snapshot_restart(parent, output, protocol, build=None):
    record = validate_snapshot(parent, protocol, build)
    shutil.copytree(str(parent), str(output / 'parent'))
    (output / 'restart_inputs').mkdir(exist_ok=False)
    method = protocol['optimizer']
    path = 'restart_inputs/' + method + '.dat'
    target = output / path
    shutil.copyfile(parent / 'checkpoint.dat', target)
    result = {'kind': record['kind'], 'parent_root': str(parent), 'parent_end_step': record['global_state'],
              'parent_evidence_sha256': sha(output / 'parent/checkpoint_restart.json'),
              'inputs': {method: {'path': path, 'sha256': sha(target),
                                'parent_checkpoint': str(parent / 'checkpoint.dat')}}}
    (output / 'restart.json').write_text(json.dumps(result, indent=2) + '\n')
    validate_snapshot_restart(output, protocol, result)
    return {method: target}


def validate_snapshot_restart(root, protocol, record):
    if sha(root / 'parent/checkpoint_restart.json') != record['parent_evidence_sha256']:
        raise ValueError('Checkpoint origin record changed')
    origin = validate_snapshot(root / 'parent', protocol)
    method = protocol['optimizer']
    if record['kind'] != origin['kind'] or record['parent_end_step'] != origin['global_state'] or set(record['inputs']) != {method}:
        raise ValueError('Restart origin/optimizer mismatch')
    item = record['inputs'][method]
    if item['path'] != 'restart_inputs/' + method + '.dat' or sha(root / item['path']) != item['sha256'] or item['sha256'] != origin['sha256']['checkpoint.dat']:
        raise ValueError('Restart input differs from the verified checkpoint')
    return record


if __name__ == '__main__':
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--state', type=int, required=True)
    parser.add_argument('--method', choices=('sr','gradient'), default='sr')
    parser.add_argument('--target-dc', type=int, help='Explicit contraction cutoff for the resumed segment')
    args = parser.parse_args()
    print(json.dumps(snapshot(args.parent, args.output, args.state, args.method, args.target_dc), indent=2))

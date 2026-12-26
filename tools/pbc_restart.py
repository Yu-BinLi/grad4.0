"""Bind a new optimization segment to validated, immutable parent endpoints."""
import json
from pathlib import Path
import shutil

from tools.pbc_protocol import checkpoint, methods, protocol_config


def prepare_restart(parent, output, protocol, build=None):
    from tools.plot_pbs_comparison import sha256, validate_comparison
    parent, output = Path(parent).resolve(strict=True), Path(output)
    protocol = protocol_config(protocol)
    if (parent / 'checkpoint_restart.json').exists():
        from tools.checkpoint_restart import prepare_snapshot_restart
        return prepare_snapshot_restart(parent, output, protocol, build)
    parent_protocol = protocol_config(json.loads((parent / 'protocol.json').read_text()))
    summary, _ = validate_comparison(parent, parent_protocol)
    if summary != json.loads((parent / 'summary.json').read_text()):
        raise ValueError('Parent report does not reproduce from its original data')
    end = parent_protocol['start_step'] + parent_protocol['steps']
    if protocol['start_step'] != end or end < 1:
        raise ValueError('Continuation step offset must equal the parent endpoint')
    for key in ('lattice_size', 'dc', 'sr_step'):
        if protocol[key] != parent_protocol[key]:
            raise ValueError('Continuation changes parent ' + key)
    if any(method not in summary['runs'] for method in methods(protocol)):
        raise ValueError('Requested optimizer is absent from parent report')
    inputs = {}
    record = {'schema_version': 1, 'parent_root': str(parent), 'parent_end_step': end,
              'parent_summary_sha256': sha256(parent / 'summary.json'),
              'parent_protocol_sha256': sha256(parent / 'protocol.json'), 'inputs': {}}
    (output / 'parent').mkdir(exist_ok=False)
    (output / 'restart_inputs').mkdir(exist_ok=False)
    for name in ('summary.json', 'protocol.json'):
        shutil.copyfile(parent / name, output / 'parent' / name)
    for method in methods(protocol):
        source = parent / method / checkpoint(method, parent_protocol['steps'])
        target = output / 'restart_inputs' / (method + '.dat')
        shutil.copyfile(source, target)
        checksum = sha256(source)
        if sha256(target) != checksum:
            raise ValueError('Restart checkpoint changed during copying')
        record['inputs'][method] = {'path': target.relative_to(output).as_posix(),
                                     'sha256': checksum, 'parent_checkpoint': str(source)}
        inputs[method] = target
    (output / 'restart.json').write_text(json.dumps(record, indent=2) + '\n', encoding='utf-8')
    return inputs


def validate_restart(root, protocol):
    from tools.plot_pbs_comparison import require, sha256
    root = Path(root)
    record = json.loads((root / 'restart.json').read_text())
    if record.get('kind') in ('sr_checkpoint_only', 'gradient_checkpoint_only'):
        from tools.checkpoint_restart import validate_snapshot_restart
        return validate_snapshot_restart(root, protocol, record)
    for name in ('summary', 'protocol'):
        require(sha256(root / 'parent' / (name + '.json')) == record['parent_' + name + '_sha256'],
                'Parent ' + name + ' checksum mismatch')
    parent = json.loads((root / 'parent/summary.json').read_text())
    previous = protocol_config(json.loads((root / 'parent/protocol.json').read_text()))
    require(parent['status'] == 'passed', 'Parent validation did not pass')
    require(record['parent_end_step'] == previous['start_step'] + previous['steps'] == protocol['start_step'],
            'Parent endpoint and continuation offset differ')
    for key in ('lattice_size', 'dc', 'sr_step'):
        require(previous[key] == protocol[key], 'Continuation changes parent ' + key)
    require(set(record['inputs']) == set(methods(protocol)), 'Restart optimizer inputs mismatch')
    for method, item in record['inputs'].items():
        source = root / item['path']
        require(not Path(item['path']).is_absolute() and '..' not in Path(item['path']).parts,
                'Invalid restart input path')
        require(source.is_file() and sha256(source) == item['sha256'] == parent['evaluations'][method]['input_sha256'],
                method + ': restart does not match parent final checkpoint')
    return record

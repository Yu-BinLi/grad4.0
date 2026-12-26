"""Remeasure frozen tensor checkpoints with the contraction used by their continuation."""
import json
from pathlib import Path

from tools.pbc_protocol import checkpoint
from tools.plot_pbs_comparison import (ENERGY_FIELDS, close, manifest, number, optimizer,
                                      require, sha256, table, validate_statistics)


def history_plan(stages, path, root, protocol):
    method = protocol['optimizer']
    require(method in ('sr', 'gradient') and protocol['start_step'] > 0,
            'An energy history requires a single resumed optimizer')
    entries = json.loads(Path(path).read_text())
    start = protocol['start_step']
    require([e['step'] for e in entries] == list(range(start + 1)), 'Incomplete historical steps')
    initial = next(s for s in stages if s['name'] == 'eval_' + method + '_initial')
    prefix = []
    for entry in entries:
        step = entry['step']
        source = Path(entry['source']).resolve(strict=True)
        require(entry['method'] == method and sha256(source) == entry['sha256'], 'Historical tensor mismatch')
        if entry.get('shared_external'):
            require(step == 0, 'Only a common initial state may use an external measurement')
            continue
        if step == start:
            require(sha256(Path(initial['input'])) == entry['sha256'], 'Restart differs from last history tensor')
            stage = dict(initial)
        else:
            name = 'history_{}_{}'.format(method, step)
            command = list(initial['command'])
            command[command.index('--input') + 1] = str(source)
            command[command.index('--out') + 1] = str(root / name)
            stage = dict(initial, name=name, command=command, input=str(source))
        stage.update(global_step=step, tensor_sha256=entry['sha256'])
        prefix.append(stage)
    (root / 'energy_history_inputs.json').write_text(json.dumps(entries, indent=2) + '\n')
    return prefix + [s for s in stages if s['name'] != initial['name']]


def record_stage(root, stage, protocol):
    """Only emit energy rows backed by a successful run, checked geometry and tensor hash."""
    folder = root / stage['name']
    method = protocol['optimizer']
    data = manifest(folder, stage['method'], protocol)
    target = root / 'energy_history.json'
    saved = json.loads(target.read_text()) if target.exists() else {}
    updates = []
    if stage['method'] == 'energy':
        rows = table(folder / 'energy_diagnostics.txt', ENERGY_FIELDS)
        require(len(rows) == 1 and rows[0]['count'] == data['observations'], 'Incorrect energy sample count')
        row = rows[0]
        validate_statistics(row, data['observations'], stage['name'])
        require(close(row['energy_per_site'], number((folder / 'Energy_out.txt').read_text().strip()))
                and close(row['sem_block'], number((folder / 'var.txt').read_text().strip())),
                'Energy/SEM files disagree')
        checksum = sha256(Path(stage['input']))
        require(checksum == data['input_sha256'] == stage.get('tensor_sha256', checksum), 'Measured tensor changed')
        step = stage.get('global_step', protocol['start_step'] + protocol['steps'])
        updates.append((step, checksum, row))
    else:
        for row in optimizer(folder, method, data, protocol):
            checksum = sha256(folder / checkpoint(method, row['state']))
            updates.append((row['global_state'], checksum, row))
    for step, checksum, row in updates:
        key = str(step)
        if key in saved:
            require(saved[key]['tensor_sha256'] == checksum, 'Conflicting tensor for the same step')
            if saved[key]['measurement'] == 'energy' and stage['method'] != 'energy':
                continue
        saved[key] = dict(method=method, step=step, tensor_sha256=checksum, measurement=stage['method'],
                          lattice_size=data['build']['lattice_size'], D=data['build']['D'], dc=data['build']['DC'],
                          j2=number(data['settings']['PBC_J2']), energy_per_site=row['energy_per_site'],
                          sem_block=row['sem_block'], ess=row['ess'], observations=data['observations'],
                          seed=data['seed'], run_directory=str(folder))
    tmp = target.with_suffix('.tmp')
    tmp.write_text(json.dumps(saved, indent=2) + '\n')
    tmp.replace(target)

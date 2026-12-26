#!/usr/bin/env python3
"""Validate and plot a PBS D8 experiment against an explicit protocol."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.pbc_protocol import checkpoint, geometry, methods, protocol_config
from tools.pbc_restart import validate_restart

SR_FIELDS = ('state energy_per_site variance sem_naive sem_block ess tau_int stats_status cg_status '
             'cg_iterations true_residual rhs_norm sampling_seconds statistics_seconds prepare_seconds '
             'cg_seconds force_scale eta').split()
GRAD_FIELDS = ('state energy_per_site variance sem_naive sem_block ess tau_int '
               'sample_statistics_rank0_seconds eta seed').split()
ENERGY_FIELDS = 'count energy_per_site variance sem_naive sem_block ess tau_int block_size block_count'.split()
CSV_FIELDS = ['method'] + SR_FIELDS + ['sample_statistics_rank0_seconds', 'seed', 'cg_tolerance',
                                    'ranks', 'samples_per_rank', 'observations', 'run_wall_seconds', 'global_state']
CU_SOURCE_SHA = '3eca628a56cadbecddb598796bea502be7d0662d67ba11b0cb7bba7f9064d2e1'
PHASES = ('sr', 'gradient', 'eval_initial', 'eval_sr_final', 'eval_gradient_final')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(value):
    result = float(str(value).replace('D', 'e').replace('d', 'e'))
    require(math.isfinite(result), 'Nonfinite number: ' + str(value))
    return result


def integer(value):
    result = number(value)
    require(result.is_integer(), 'Expected integer: ' + str(value))
    return int(result)


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-13)


def sha256(path):
    checksum = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            checksum.update(block)
    return checksum.hexdigest()


def table(path, fields):
    rows = []
    for line_index, line in enumerate(path.read_text(encoding='utf-8').splitlines(), 1):
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        values = [number(value) for value in line.split()]
        require(len(values) == len(fields), '{}:{}: incorrect column count'.format(path, line_index))
        row = dict(zip(fields, values))
        if 'state' in row:
            row['state'] = integer(row['state'])
        rows.append(row)
    return rows


def manifest(folder, method, protocol):
    data = json.loads((folder / 'run.json').read_text(encoding='utf-8'))
    prefix = folder.name + ': '
    require(type(data.get('returncode')) is int and data['returncode'] == 0,
            prefix + 'run did not finish successfully')
    require(number(data['wall_seconds']) > 0, prefix + 'invalid wall time')
    config, settings, command = data['build'], data['settings'], data['command']
    for key, expected in dict(geometry(protocol['lattice_size']), D=8, DC=protocol['dc']).items():
        require(config.get(key) == expected, prefix + 'compiled ' + key + ' mismatch')
    for key in ('input_sha256', 'executable_sha256'):
        require(isinstance(data.get(key), str) and re.fullmatch('[0-9a-f]{64}', data[key]) is not None,
                prefix + 'invalid ' + key)
    require(config.get('executable_sha256') == data['executable_sha256'], prefix + 'executable metadata mismatch')
    require(settings.get('PBC_METHOD') == method, prefix + 'method mismatch')
    require(number(settings['PBC_J2']) == 0.5, prefix + 'J2/J1 mismatch')
    require(integer(settings['PBC_STEPS']) == (0 if method == 'energy' else protocol['steps']), prefix + 'update count mismatch')
    require(integer(settings['PBC_SEED']) == protocol['evaluation_seed' if method == 'energy' else 'seed'],
            prefix + 'seed does not match protocol')
    require(close(number(settings['PBC_SR_STEP']), protocol['sr_step']), prefix + 'SR alpha mismatch')
    require(integer(settings['PBC_THERMAL_SWEEPS']) == 30, prefix + 'thermal sweeps mismatch')
    require(integer(settings['PBC_GRAD_DECAY_START']) == 15 - protocol['start_step'],
            prefix + 'gradient decay schedule was reset or changed')
    for key, expected in (('PBC_GRAD_STEP', .003), ('PBC_GRAD_DECAY', .93), ('PBC_GRAD_MIN_STEP', .0001)):
        require(close(number(settings[key]), expected), prefix + 'gradient schedule ' + key + ' mismatch')
    require(isinstance(command, list) and command.count('-n') == 1 and '--hostfile' in command,
            prefix + 'MPI ranks or allocated hostfile missing')
    ranks = integer(command[command.index('-n') + 1])
    samples = integer(settings['PBC_SAMPLES'])
    require(ranks > 0 and samples > 0 and ranks * samples >= protocol['min_samples'],
            prefix + 'requires positive sampling counts and at least {} global observations'.format(protocol['min_samples']))
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        require(str(data['threads'].get(key)) == '1', prefix + key + ' must equal 1')
    data.update(ranks=ranks, samples_per_rank=samples, observations=ranks * samples,
                seed=integer(settings['PBC_SEED']))
    return data


def validate_cu(data, label, size=4):
    provenance = data['initial_state']
    conversion = provenance.get('conversion', {})
    require(provenance.get('kind') == 'cluster_update' and provenance.get('catalog_coupling_ratio') == 0.5,
            label + ': matching-D cluster-update provenance required')
    for key, expected in (('source_D', 8), ('target_D', 8), ('lattice_size', size),
                          ('J2_over_J1', 0.5), ('source_sha256', CU_SOURCE_SHA),
                          ('output_sha256', data['input_sha256'])):
        require(conversion.get(key) == expected, label + ': CU ' + key + ' mismatch')


def validate_statistics(row, count, label):
    for key in ('variance', 'sem_naive', 'sem_block', 'tau_int'):
        require(row[key] >= 0, label + ': negative ' + key)
    require(0 < row['ess'] <= count + 1e-8, label + ': ESS outside observation budget')


def optimizer(folder, method, data, protocol):
    fields = SR_FIELDS if method == 'sr' else GRAD_FIELDS
    rows = table(folder / ('SR_diagnostics.dat' if method == 'sr' else 'gradient_diagnostics.dat'), fields)
    expected = list(range(protocol['steps'] + 1))
    require([row['state'] for row in rows] == expected, method + ': expected measured states 0..' + str(protocol['steps']))
    efields = ['state', 'energy_per_site', 'sem_block'] if method == 'sr' else ['state', 'energy_per_site']
    energies = table(folder / ('SR_E.dat' if method == 'sr' else 'gradE.txt'), efields)
    sems = energies if method == 'sr' else table(folder / 'var.txt', ['state', 'sem_block'])
    require([row['state'] for row in energies] == expected and [row['state'] for row in sems] == expected,
            method + ': energy/SEM state indices mismatch')
    settings = data['settings']
    rtol, atol = number(settings.get('PBC_SR_RTOL', '1e-8')), number(settings.get('PBC_SR_ATOL', '1e-12'))
    require(rtol >= 0 and atol >= 0, method + ': negative SR tolerance')
    if method == 'sr':
        max_iterations = integer(settings['PBC_SR_MAXITER'])
        fallback_limit = integer(settings.get('PBC_SR_FALLBACK_MAXITER', '0'))
        space = settings.get('PBC_SR_SOLVER', 'auto')
        require(space in ('parameter', 'sample', 'auto') and min(max_iterations, fallback_limit) >= 0,
                'sr: invalid solver settings')
        side = protocol['lattice_size']
        parameters = 2 * side**2 * data['build']['D']**4
        if space == 'sample' or (space == 'auto' and side >= 16 and parameters > data['observations']):
            max_iterations = max(max_iterations, fallback_limit)
    for row, energy, sem in zip(rows, energies, sems):
        label = '{} state {}'.format(method, row['state'])
        validate_statistics(row, data['observations'], label)
        require(close(row['energy_per_site'], energy['energy_per_site']) and close(row['sem_block'], sem['sem_block']),
                label + ': energy/SEM files disagree')
        if method == 'sr':
            require(settings.get('PBC_SR_ENERGY') == 'total' and close(number(settings['PBC_SR_SHIFT']), 0.001),
                    label + ': SR force convention or shift mismatch')
            require(close(row['eta'], number(settings['PBC_SR_STEP'])) and close(row['eta'], protocol['sr_step'])
                    and row['force_scale'] == protocol['lattice_size'] ** 2, label + ': SR alpha/force scale mismatch')
            require(row['stats_status'] == 0 and row['rhs_norm'] >= 0 and row['true_residual'] >= 0,
                    label + ': statistics failure or invalid CG norm')
            require(0 <= integer(row['cg_iterations']) <= max_iterations,
                    label + ': invalid CG iteration count')
            for key in ('sampling_seconds', 'statistics_seconds', 'prepare_seconds', 'cg_seconds'):
                require(row[key] >= 0, label + ': negative ' + key)
            if row['state'] < protocol['steps']:
                tolerance = max(atol, rtol * row['rhs_norm'])
                require(row['cg_status'] in (0, 1) and row['true_residual'] <= tolerance,
                        label + ': unsuccessful CG status or true residual above tolerance')
                row['cg_tolerance'] = tolerance
            else:
                require(row['cg_status'] == -1 and row['cg_iterations'] == 0,
                        label + ': final state must be measured without another CG update')
        else:
            require(row['seed'] == data['seed'] and row['sample_statistics_rank0_seconds'] >= 0,
                    label + ': seed mismatch or negative sampling time')
            eta = max(number(settings['PBC_GRAD_MIN_STEP']), number(settings['PBC_GRAD_STEP']) *
                      number(settings['PBC_GRAD_DECAY']) ** max(0, row['state'] + 1 - integer(settings['PBC_GRAD_DECAY_START'])))
            require(close(row['eta'], eta), label + ': gradient step does not match manifest')
        row.update(method=method, ranks=data['ranks'], samples_per_rank=data['samples_per_rank'],
                   observations=data['observations'], run_wall_seconds=data['wall_seconds'])
        if protocol['start_step']:
            row['global_state'] = row['state'] + protocol['start_step']
        checkpoint = folder / (('Tensor_SR' if method == 'sr' else 'tensor') + str(row['state']) + '.dat')
        require(checkpoint.is_file(), label + ': missing tensor checkpoint')
    return rows


def validate_comparison(root, protocol=None):
    protocol = protocol_config(protocol)
    selected = methods(protocol)
    root = Path(root)
    resumed = protocol['start_step'] > 0
    initial_phases = tuple('eval_' + method + '_initial' for method in selected) if resumed else ('eval_initial',)
    phases = selected + initial_phases + tuple('eval_' + method + '_final' for method in selected)
    manifests = {phase: manifest(root / phase, phase if phase in selected else 'energy', protocol) for phase in phases}
    reference = manifests[selected[0]]
    for phase, data in manifests.items():
        for key in ('ranks', 'samples_per_rank', 'observations', 'executable_sha256'):
            require(data[key] == reference[key], phase + ': comparison ' + key + ' mismatch')
    restart = validate_restart(root, protocol) if resumed else None
    if resumed:
        for method in selected:
            expected = restart['inputs'][method]['sha256']
            for phase in (method, 'eval_' + method + '_initial'):
                require(manifests[phase]['input_sha256'] == expected and
                        manifests[phase]['initial_state'].get('kind') == 'explicit_file',
                        phase + ': continuation input does not match parent checkpoint')
            require(sha256(root / method / checkpoint(method, 0)) == expected,
                    method + ': initial checkpoint differs from resumed tensor')
    else:
        for phase in selected + initial_phases:
            validate_cu(manifests[phase], phase, protocol['lattice_size'])
            require(manifests[phase]['input_sha256'] == reference['input_sha256'], phase + ': initial input hash mismatch')
    evaluation_seed = manifests[initial_phases[0]]['seed']
    require(evaluation_seed != reference['seed'] and all(manifests[phase]['seed'] == evaluation_seed for phase in phases[len(selected):]),
            'Energy evaluations require a common seed distinct from optimization')
    trajectories = {method: optimizer(root / method, method, manifests[method], protocol) for method in selected}
    initial_sha = sha256(root / selected[0] / checkpoint(selected[0], 0))
    if len(selected) == 2 and not resumed:
        require(initial_sha == sha256(root / 'gradient' / 'tensor0.dat'), 'Initial tensor checkpoint hashes differ')
        for key in ('energy_per_site', 'sem_block'):
            require(close(trajectories['sr'][0][key], trajectories['gradient'][0][key]), 'Initial sampled ' + key + ' differs')
    evaluations = {}
    initial_endpoints = [(method + '_initial', 'eval_' + method + '_initial',
                          root / restart['inputs'][method]['path']) for method in selected] if resumed else [('initial', 'eval_initial', None)]
    endpoints = initial_endpoints + [
        (method, 'eval_' + method + '_final', root / method / checkpoint(method, protocol['steps'])) for method in selected]
    for label, phase, final_checkpoint in endpoints:
        data = manifests[phase]
        if final_checkpoint is not None:
            require(data['input_sha256'] == sha256(final_checkpoint), phase + ': evaluation input does not match final checkpoint')
        rows = table(root / phase / 'energy_diagnostics.txt', ENERGY_FIELDS)
        require(len(rows) == 1, phase + ': expected one energy estimate')
        row = rows[0]
        require(integer(row['count']) == data['observations'], phase + ': measured count differs from >=10000 budget')
        validate_statistics(row, data['observations'], phase)
        require(integer(row['block_size']) >= 1 and integer(row['block_count']) >= 1, phase + ': invalid blocking metadata')
        for filename, key in (('Energy_out.txt', 'energy_per_site'), ('var.txt', 'sem_block')):
            require(close(number((root / phase / filename).read_text().strip()), row[key]), phase + ': energy/SEM output mismatch')
        row.update(input_sha256=data['input_sha256'], seed=data['seed'], wall_seconds=data['wall_seconds'])
        evaluations[label] = row
    runs = {method: {'initial': rows[0], 'final': rows[-1], 'minimum_ess': min(row['ess'] for row in rows),
                     'wall_seconds': manifests[method]['wall_seconds'], 'seed': manifests[method]['seed']}
            for method, rows in trajectories.items()}
    summary = {'status': 'passed', 'configuration': {'lattice_size': protocol['lattice_size'], 'D': 8, 'DC': protocol['dc'], 'updates': protocol['steps'],
               'sr_step': protocol['sr_step'], 'optimizer': protocol['optimizer'],
               'ranks': reference['ranks'], 'samples_per_rank': reference['samples_per_rank'],
               'observations_per_state': reference['observations'], 'J2_over_J1': 0.5},
               'input_sha256': reference['input_sha256'], 'initial_checkpoint_sha256': initial_sha,
               'executable_sha256': reference['executable_sha256'], 'runs': runs, 'evaluations': evaluations,
               'note': 'Observations and ESS differ. Blocking SEM does not include TRG cutoff bias or establish equilibration. '
                       'Endpoint estimates use a common seed independent of optimization; their errors can be correlated.'}
    if resumed:
        summary['configuration'].update(start_step=protocol['start_step'], end_step=protocol['start_step'] + protocol['steps'])
        summary['input_sha256'] = {method: manifests[method]['input_sha256'] for method in selected}
        summary['initial_checkpoint_sha256'] = {method: sha256(root / method / checkpoint(method, 0)) for method in selected}
        summary['restart'] = restart
    return summary, [row for method in selected for row in trajectories[method]]


def plot(summary, rows, root):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    colors = {'sr': '#0072B2', 'gradient': '#D55E00', 'initial': '#687078'}
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'pdf.fonttype': 42})
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.9), sharey=True, gridspec_kw={'width_ratios': [1.7, 1]})
    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.22, top=0.73, wspace=0.15)
    config = summary['configuration']
    title = 'SR vs gradient optimization' if len(summary['runs']) == 2 else next(iter(summary['runs'])).upper() + ' optimization'
    fig.suptitle(title, y=0.96, fontsize=16, fontweight='bold')
    size = str(config['lattice_size'])
    initial_label = 'method-specific restart at step ' + str(config['start_step']) if config.get('start_step') else 'CU initial state'
    fig.text(0.5, 0.885, '$' + size + r'\times' + size + r'$ PBC  |  $D=8$  |  $D_c=' + str(config['DC']) +
             r'$  |  $J_2/J_1=0.5$  |  ' + initial_label, ha='center', fontsize=9)
    fig.text(0.5, 0.835, r'SR $\alpha=' + str(config['sr_step']) + r'$ (total-energy force)', ha='center', fontsize=9)
    for method, marker, label in (('sr', 'o', 'SR'), ('gradient', 's', 'Gradient (random sign)')):
        selected = [row for row in rows if row['method'] == method]
        if not selected:
            continue
        axes[0].errorbar([row.get('global_state', row['state']) for row in selected], [row['energy_per_site'] for row in selected],
                         yerr=[row['sem_block'] for row in selected], color=colors[method], marker=marker,
                         linewidth=1.5, markersize=4, capsize=2, elinewidth=0.8, label=label)
    axes[0].legend(frameon=False, loc='best', fontsize=9)
    axes[0].set_xlabel('Iteration')
    axes[0].set_ylabel(r'Energy per site, $E/N$')
    axes[0].xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
    axes[0].set_title('Optimization trajectory', loc='left', fontweight='bold', pad=12)
    endpoints = list(summary['evaluations'])
    for index, method in enumerate(endpoints):
        row = summary['evaluations'][method]
        axes[1].errorbar(index, row['energy_per_site'], yerr=row['sem_block'], color=colors[method.replace('_initial', '')],
                         marker='o', markersize=6, capsize=4, linestyle='none')
    axes[1].set_xticks(list(range(len(endpoints))))
    labels = {'sr': 'SR', 'gradient': 'Gradient'}
    if config.get('start_step'):
        axes[1].set_xticklabels([labels[method.replace('_initial', '')] + '\nstep ' +
                                str(config['start_step'] if method.endswith('_initial') else config['end_step'])
                                for method in endpoints], fontsize=8)
    else:
        axes[1].set_xticklabels(['Initial CU'] + [labels[method] + '\n{} steps'.format(config['updates']) for method in endpoints[1:]])
    axes[1].set_xlim(-0.5, len(endpoints) - 0.5)
    axes[1].set_title('Independent evaluation', loc='left', fontweight='bold', pad=12)
    for axis in axes:
        axis.grid(axis='y', color='#E5E8EC', linewidth=0.7)
        for side in ('top', 'right'):
            axis.spines[side].set_visible(False)
    config = summary['configuration']
    fig.text(0.5, 0.10, '{:,} observations/state = {} ranks x {} samples/rank; bars show +/-1 blocking SEM'.format(
        config['observations_per_state'], config['ranks'], config['samples_per_rank']), ha='center', fontsize=9)
    fig.text(0.5, 0.045, 'Approximate TRG energies; SEM excludes cutoff bias. Evaluation uses a new seed.', ha='center', fontsize=9)
    for extension in ('png', 'pdf'):
        fig.savefig(str(root / ('energy_vs_iteration.' + extension)), dpi=220, facecolor='white')
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True, type=Path)
    parser.add_argument('--protocol', type=Path, help='Explicit expected protocol; defaults to the historical Dc10 experiment')
    parser.add_argument('--no-plot', action='store_true', help='Validate and save data without importing matplotlib')
    args = parser.parse_args(argv)
    root = args.root.resolve()
    try:
        protocol = json.loads(args.protocol.read_text(encoding='utf-8')) if args.protocol else None
        summary, rows = validate_comparison(root, protocol)
        if not args.no_plot:
            plot(summary, rows, root)
        with (root / 'trajectory.csv').open('w', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=CSV_FIELDS)
            writer.writeheader()
            writer.writerows(rows)
    except (OSError, ValueError, KeyError, TypeError, IndexError, ImportError) as error:
        summary = {'status': 'failed', 'artifacts_valid': False, 'errors': [str(error)]}
        if root.is_dir():
            (root / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')
        print(json.dumps(summary), file=sys.stderr)
        return 1
    (root / 'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print(json.dumps({'status': 'passed', 'root': str(root), 'observations_per_state': summary['configuration']['observations_per_state']}))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

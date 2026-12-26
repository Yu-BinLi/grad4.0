#!/usr/bin/env python3
"""Validate and summarize the fixed 4x4,D8,Dc10 CU optimizer comparison."""
import argparse
import csv
import json
import math
from pathlib import Path
import re


DEFAULT_ROOT = Path(__file__).resolve().parents[1] / 'docs' / 'd8-validation'
STEPS, RANKS, SAMPLES, SEED = 10, 4, 16, 1731
CU_SOURCE_SHA = '3eca628a56cadbecddb598796bea502be7d0662d67ba11b0cb7bba7f9064d2e1'
SR_FIELDS = ('state energy_per_site variance sem_naive sem_block ess tau_int stats_status cg_status '
             'cg_iterations true_residual rhs_norm sampling_seconds statistics_seconds '
             'prepare_seconds cg_seconds force_scale eta').split()
GRAD_FIELDS = ('state energy_per_site variance sem_naive sem_block ess tau_int '
               'sample_statistics_rank0_seconds eta seed').split()
TIMES = ('sampling_seconds', 'statistics_seconds', 'prepare_seconds', 'cg_seconds',
         'sample_statistics_rank0_seconds')
CSV_FIELDS = ['method', 'state', 'energy_per_site', 'sem_block', 'sem_naive', 'variance', 'ess', 'tau_int',
              'stats_status', 'cg_status', 'cg_iterations', 'true_residual', 'rhs_norm', 'cg_tolerance'] + list(TIMES) + [
                  'recorded_phase_seconds', 'force_scale', 'eta', 'seed', 'measurement_only', 'run_wall_seconds']
UNCERTAINTY_NOTE = ('Each rank has 16 samples (<32), so no blocking level is evaluated. '
                    'Trajectory SEM/ESS cannot resolve serial correlation; these are not independent energy evaluations.')


def number(value):
    return float(str(value).replace('D', 'e').replace('d', 'e'))


def close(a, b):
    return math.isclose(a, b, rel_tol=1.0e-12, abs_tol=1.0e-13)


def check(report, condition, message):
    if not condition:
        report['errors'].append(message)


def finite_json(value):
    if isinstance(value, dict):
        return {key: finite_json(item) for key, item in value.items()}
    if isinstance(value, list):
        return [finite_json(item) for item in value]
    return None if isinstance(value, float) and not math.isfinite(value) else value


def read_text(path, report):
    if not path.is_file():
        report['incomplete_reasons'].append('Missing ' + str(path))
        return None
    try:
        return path.read_text(encoding='utf-8')
    except (OSError, UnicodeError) as error:
        report['errors'].append(str(path) + ': ' + str(error))
        return None


def read_table(path, fields, report):
    text = read_text(path, report)
    if text is None:
        return []
    rows = []
    for line_number, line in enumerate(text.splitlines(), 1):
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        try:
            values = [number(token) for token in line.split()]
            if len(values) != len(fields) or not all(math.isfinite(value) for value in values):
                raise ValueError('wrong column count or nonfinite numeric value')
            if not values[0].is_integer():
                raise ValueError('noninteger state index')
            row = dict(zip(fields, values))
            row['state'] = int(row['state'])
            rows.append(row)
        except ValueError as error:
            report['errors'].append('{0}:{1}: {2}'.format(path, line_number, error))
    return rows


def validate_states(rows, name, report, completed):
    states = [row['state'] for row in rows]
    expected = list(range(STEPS + 1))
    if states != expected:
        message = name + ': expected states 0..10, found ' + str(states)
        target = 'incomplete_reasons' if not completed and states == expected[:len(states)] else 'errors'
        report[target].append(message)


def validate_manifest(manifest, method, report):
    settings = manifest.get('settings', {})
    build = manifest.get('build', {})
    provenance = manifest.get('initial_state', {})
    conversion = provenance.get('conversion', {})
    entry = provenance.get('catalog_entry', {})
    for key, value in (('D', 8), ('DC', 10), ('L', 2), ('BASE', 2), ('lattice_size', 4)):
        check(report, isinstance(build, dict) and build.get(key) == value, 'Compiled ' + key + ' must equal ' + str(value))
    for key, value in (('PBC_STEPS', STEPS), ('PBC_SAMPLES', SAMPLES), ('PBC_SEED', SEED), ('PBC_THERMAL_SWEEPS', 30)):
        try:
            actual = int(settings.get(key, 30 if key == 'PBC_THERMAL_SWEEPS' else -1))
            check(report, actual == value, key + ' must equal ' + str(value))
        except (TypeError, ValueError):
            report['errors'].append('Invalid ' + key)
    check(report, settings.get('PBC_METHOD') == method, 'PBC_METHOD mismatch')
    check(report, settings.get('PBC_INPUT') == manifest.get('input'), 'PBC_INPUT differs from recorded input')
    parameters = [('PBC_SR_STEP', 0.02), ('PBC_SR_SHIFT', 0.001)] if method == 'sr' else [('PBC_GRAD_STEP', 0.003)]
    for key, value in parameters:
        try:
            check(report, close(number(settings.get(key, value)), value), key + ' mismatch')
        except (TypeError, ValueError):
            report['errors'].append('Invalid ' + key)
    if method == 'sr':
        check(report, settings.get('PBC_SR_ENERGY', 'total') == 'total', 'SR energy convention must be total')
        check(report, str(settings.get('PBC_SR_MAXITER', '1000')) == '1000', 'PBC_SR_MAXITER must equal 1000')
    try:
        command = manifest['command']
        check(report, command.count('-n') == 1 and int(command[command.index('-n') + 1]) == RANKS,
              'MPI command must use four ranks')
    except (KeyError, AttributeError, TypeError, ValueError, IndexError):
        report['errors'].append('Cannot verify MPI rank count')
    input_hash = manifest.get('input_sha256', '')
    check(report, isinstance(input_hash, str) and re.fullmatch(r'[0-9a-f]{64}', input_hash) is not None,
          'Invalid input SHA256')
    check(report, provenance.get('kind') == 'cluster_update', 'CU initial-state provenance is required')
    for key, value in (('source_D', 8), ('target_D', 8), ('lattice_size', 4), ('J2_over_J1', 0.5)):
        check(report, conversion.get(key) == value, 'CU conversion ' + key + ' mismatch')
    check(report, conversion.get('output_sha256') == input_hash, 'CU output SHA256 differs from input SHA256')
    source_hash = conversion.get('source_sha256', '')
    check(report, source_hash == CU_SOURCE_SHA, 'CU source SHA256 differs from the pinned D8 source')
    check(report, entry.get('D') == 8 and entry.get('sha256') == source_hash, 'CU catalog entry differs from conversion')
    check(report, provenance.get('catalog_coupling_ratio') == 0.5, 'CU catalog coupling must equal 0.5')
    check(report, isinstance(manifest.get('executable_sha256'), str)
          and re.fullmatch(r'[0-9a-f]{64}', manifest['executable_sha256']) is not None,
          'Invalid executable SHA256')
    check(report, isinstance(build, dict) and build.get('executable_sha256') == manifest.get('executable_sha256'),
          'Build executable SHA256 differs from run manifest')
    for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
        check(report, str(manifest.get('threads', {}).get(key)) == '1', key + ' must equal one')
    if 'returncode' not in manifest:
        report['incomplete_reasons'].append('run.json has no final returncode')
    else:
        check(report, type(manifest['returncode']) is int and manifest['returncode'] == 0, 'Nonzero/invalid run returncode')
    if 'wall_seconds' in manifest:
        try:
            wall = number(manifest['wall_seconds'])
            check(report, math.isfinite(wall) and wall > 0, 'Invalid wall_seconds')
        except (TypeError, ValueError):
            report['errors'].append('Invalid wall_seconds')
    else:
        report['incomplete_reasons'].append('run.json has no final wall_seconds')


def summarize_run(directory, method):
    report = {'directory': str(directory), 'errors': [], 'incomplete_reasons': []}
    manifest = {}
    text = read_text(directory / 'run.json', report)
    if text is not None:
        try:
            manifest = json.loads(text)
            if not isinstance(manifest, dict):
                raise ValueError('run.json must contain an object')
            validate_manifest(manifest, method, report)
        except (ValueError, TypeError, AttributeError) as error:
            report['errors'].append('Invalid run.json: ' + str(error))
            manifest = {}
    completed = manifest.get('returncode') is not None
    try:
        wall = number(manifest.get('wall_seconds'))
        if not math.isfinite(wall):
            wall = None
    except (TypeError, ValueError):
        wall = None
    log = read_text(directory / 'log', report)
    if log is not None:
        headers = re.findall(r'PBC run method=\s*(\w+)\s+L=\s*(\d+)\s+D=\s*(\d+)\s+Dc=\s*(\d+)\s+J2=\s*(\S+)', log)
        if not headers and not completed:
            report['incomplete_reasons'].append('No runtime configuration in log yet')
        else:
            try:
                valid = bool(headers) and all(h[0] == method and tuple(map(int, h[1:4])) == (4, 8, 10)
                                             and number(h[4]) == 0.5 for h in headers)
            except ValueError:
                valid = False
            check(report, valid, 'Runtime log configuration mismatch')
        check(report, re.search(r'MPI_ABORT|SIGSEGV|Program received signal|Fortran runtime error|SR stopped', log, re.I) is None,
              'Runtime log contains a failure marker')
    fields = SR_FIELDS if method == 'sr' else GRAD_FIELDS
    rows = read_table(directory / ('SR_diagnostics.dat' if method == 'sr' else 'gradient_diagnostics.dat'), fields, report)
    energy = read_table(directory / ('SR_E.dat' if method == 'sr' else 'gradE.txt'),
                        ['state', 'energy_per_site', 'sem_block'] if method == 'sr' else ['state', 'energy_per_site'], report)
    sem = read_table(directory / 'var.txt', ['state', 'sem_block'], report) if method == 'gradient' else energy
    for name, table in (('diagnostics', rows), ('energy', energy), ('SEM', sem)):
        validate_states(table, name, report, completed)
    energy_by_state = {row['state']: row for row in energy}
    sem_by_state = {row['state']: row for row in sem}
    settings = manifest.get('settings', {})
    try:
        rtol, atol = number(settings.get('PBC_SR_RTOL', 1.0e-8)), number(settings.get('PBC_SR_ATOL', 1.0e-12))
        if not all(math.isfinite(value) and value >= 0 for value in (rtol, atol)):
            raise ValueError('nonfinite or negative tolerance')
    except (ValueError, TypeError) as error:
        report['errors'].append('Invalid SR tolerance: ' + str(error))
        rtol, atol = 1.0e-8, 1.0e-12
    for row in rows:
        state = row['state']
        prefix = method + ' state ' + str(state) + ': '
        check(report, state in energy_by_state and close(row['energy_per_site'], energy_by_state[state]['energy_per_site']), prefix + 'energy files disagree')
        check(report, state in sem_by_state and close(row['sem_block'], sem_by_state[state]['sem_block']), prefix + 'SEM files disagree')
        check(report, all(row[key] >= 0 for key in ('variance', 'sem_naive', 'sem_block', 'tau_int'))
              and 0 < row['ess'] <= RANKS * SAMPLES + 1.0e-10, prefix + 'invalid statistics')
        check(report, all(row.get(key, 0) >= 0 for key in TIMES), prefix + 'negative phase time')
        if method == 'sr':
            check(report, row['stats_status'] == 0, prefix + 'nonzero statistics status')
            check(report, row['cg_iterations'].is_integer() and 0 <= row['cg_iterations'] <= 1000,
                  prefix + 'invalid CG iterations or iteration limit exceeded')
            check(report, row['rhs_norm'] >= 0 and row['true_residual'] >= 0, prefix + 'negative CG norm')
            check(report, row['force_scale'] == 16 and close(row['eta'], 0.02), prefix + 'SR force scale/eta mismatch')
            if state < STEPS:
                row['cg_tolerance'] = max(atol, rtol * row['rhs_norm'])
                check(report, row['cg_status'] in (0, 1), prefix + 'unsuccessful CG status')
                check(report, math.isfinite(row['cg_tolerance']) and row['true_residual'] <= row['cg_tolerance'],
                      prefix + 'true residual exceeds finite tolerance')
            elif state == STEPS:
                check(report, row['cg_status'] == -1, prefix + 'final state must be measurement-only (CG=-1)')
                check(report, row['cg_iterations'] == 0, prefix + 'final state must have zero CG iterations')
        else:
            check(report, row['seed'] == SEED, prefix + 'diagnostic seed mismatch')
            check(report, close(row['eta'], 0.003), prefix + 'gradient eta must equal 0.003')
        row.update(method=method, measurement_only=state == STEPS, run_wall_seconds=wall)
        row['recorded_phase_seconds'] = sum(row.get(key, 0) for key in TIMES)
    report.update(returncode=manifest.get('returncode'), wall_seconds=wall,
                  build=manifest.get('build'), input_sha256=manifest.get('input_sha256'),
                  source_sha256=manifest.get('initial_state', {}).get('conversion', {}).get('source_sha256'),
                  executable_sha256=manifest.get('executable_sha256'), states=[row['state'] for row in rows],
                  initial=rows[0] if rows and rows[0]['state'] == 0 else None,
                  final=rows[-1] if rows and rows[-1]['state'] == STEPS else None,
                  phase_totals_seconds={key: sum(row.get(key, 0) for row in rows) for key in TIMES},
                  sr_tolerances={'rtol': rtol, 'atol': atol} if method == 'sr' else None)
    if rows:
        report['minimum_observed_energy_per_site'] = min(row['energy_per_site'] for row in rows)
        report['minimum_observed_ess'] = min(row['ess'] for row in rows)
        if report['initial'] is not None and report['final'] is not None:
            report['energy_change_per_site'] = report['final']['energy_per_site'] - report['initial']['energy_per_site']
    report['status'] = 'failed' if report['errors'] else ('incomplete' if report['incomplete_reasons'] else 'passed')
    return report, rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=DEFAULT_ROOT)
    args = parser.parse_args(argv)
    root = args.root.resolve()
    runs, trajectory = {}, []
    for method in ('sr', 'gradient'):
        directory = root / ('d8dc10-' + method + '-s1731-k10-n64-20261115')
        runs[method], rows = summarize_run(directory, method)
        trajectory.extend(rows)
    sr, gradient = runs['sr'], runs['gradient']
    comparisons = {}
    for key in ('input_sha256', 'source_sha256', 'executable_sha256'):
        comparisons['same_' + key] = sr.get(key) == gradient.get(key) if sr.get(key) and gradient.get(key) else None
    for key in ('energy_per_site', 'sem_block'):
        comparisons['same_initial_' + key] = (close(sr['initial'][key], gradient['initial'][key])
                                              if sr['initial'] and gradient['initial'] else None)
    status = ('failed' if any(run['status'] == 'failed' for run in runs.values()) or False in comparisons.values()
              else 'passed' if all(run['status'] == 'passed' for run in runs.values()) and all(comparisons.values())
              else 'incomplete')
    summary = {'status': status, 'configuration': {'lattice_size': 4, 'D': 8, 'DC': 10, 'updates': STEPS,
               'ranks': RANKS, 'samples_per_rank': SAMPLES, 'samples_global_per_state': RANKS * SAMPLES,
               'thermal_sweeps': 30, 'seed': SEED}, 'uncertainty_note': UNCERTAINTY_NOTE,
               'timing_note': 'SR phase times are MPI maxima per phase; gradient sample/statistics time is rank 0 only. '
                              'Their sums exclude some update/checkpoint/startup work and are not identical timing scopes.',
               'comparisons': comparisons, 'runs': runs}
    root.mkdir(parents=True, exist_ok=True)
    (root / 'summary.json').write_text(json.dumps(finite_json(summary), indent=2, allow_nan=False) + '\n', encoding='utf-8')
    with (root / 'trajectory.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=CSV_FIELDS, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(finite_json(trajectory))
    print(status + ': ' + str(root / 'summary.json'))
    return {'passed': 0, 'failed': 1, 'incomplete': 2}[status]


if __name__ == '__main__':
    raise SystemExit(main())

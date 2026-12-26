"""Synthetic result contracts; these tests never run an optimizer or MPI."""
import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

TOOL = Path(__file__).resolve().parents[2] / 'tools' / 'plot_pbs_comparison.py'


def load_tool():
    spec = importlib.util.spec_from_file_location('plot_pbs_comparison_test', TOOL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fixture(root):
    """Hand specified 56-rank, 179-observation result, including real file hashes."""
    initial_hash = digest(b'prepared CU input\n')
    executable_hash = digest(b'executable')
    cu = {'kind': 'cluster_update', 'catalog_coupling_ratio': 0.5,
          'conversion': {'source_D': 8, 'target_D': 8, 'lattice_size': 4,
                         'J2_over_J1': 0.5, 'source_sha256':
                         '3eca628a56cadbecddb598796bea502be7d0662d67ba11b0cb7bba7f9064d2e1',
                         'output_sha256': initial_hash}}
    common = {
        'returncode': 0, 'wall_seconds': 123.0, 'input_sha256': initial_hash,
        'executable_sha256': executable_hash,
        'build': {'D': 8, 'DC': 10, 'L': 2, 'BASE': 2, 'lattice_size': 4,
                  'executable_sha256': executable_hash},
        'command': ['mpirun', '--bind-to', 'none', '-n', '56', '--hostfile', '/allocation', '/exe'],
        'threads': dict.fromkeys(('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'), '1'),
        'initial_state': cu,
        'settings': {'PBC_METHOD': 'sr', 'PBC_STEPS': '10', 'PBC_SAMPLES': '179',
                     'PBC_SEED': '1731', 'PBC_J2': '0.5', 'PBC_THERMAL_SWEEPS': '30',
                     'PBC_SR_ENERGY': 'total', 'PBC_SR_STEP': '0.02',
                     'PBC_SR_SHIFT': '0.001', 'PBC_SR_RTOL': '1e-8',
                     'PBC_SR_ATOL': '1e-12', 'PBC_SR_MAXITER': '1000',
                     'PBC_GRAD_STEP': '0.003', 'PBC_GRAD_DECAY': '0.93',
                     'PBC_GRAD_DECAY_START': '15', 'PBC_GRAD_MIN_STEP': '0.0001'}}
    for method in ('sr', 'gradient'):
        folder = root / method
        folder.mkdir()
        manifest = copy.deepcopy(common)
        manifest['settings']['PBC_METHOD'] = method
        (folder / 'run.json').write_text(json.dumps(manifest))
        rows, energies, sems = [], [], []
        for state in range(11):
            energy = -0.52 - state * (0.0002 if method == 'sr' else 0.0001)
            base = [state, energy, 0.0004, 0.0002, 0.00025, 6400, 0.783125]
            if method == 'sr':
                values = base + [0, 0 if state < 10 else -1, 12 if state < 10 else 0,
                                 1e-10 if state < 10 else 0, 0.1 if state < 10 else 0,
                                 100, 0.1, 0.1, 2, 16, 0.02]
                energies.append('{} {} 0.00025\n'.format(state, energy))
            else:
                values = base + [100, 0.003, 1731]
                energies.append('{} {}\n'.format(state, energy))
                sems.append('{} 0.00025\n'.format(state))
            rows.append(' '.join(map(str, values)) + '\n')
            name = ('Tensor_SR' if method == 'sr' else 'tensor') + str(state) + '.dat'
            payload = b'native CU checkpoint\n' if state == 0 else (method + str(state)).encode()
            (folder / name).write_bytes(payload)
        diag = 'SR_diagnostics.dat' if method == 'sr' else 'gradient_diagnostics.dat'
        (folder / diag).write_text(''.join(rows))
        (folder / ('SR_E.dat' if method == 'sr' else 'gradE.txt')).write_text(''.join(energies))
        if sems:
            (folder / 'var.txt').write_text(''.join(sems))
    for phase, checkpoint in (('eval_initial', None), ('eval_sr_final', root / 'sr' / 'Tensor_SR10.dat'),
                              ('eval_gradient_final', root / 'gradient' / 'tensor10.dat')):
        folder = root / phase
        folder.mkdir()
        manifest = copy.deepcopy(common)
        manifest['settings'].update(PBC_METHOD='energy', PBC_STEPS='0', PBC_SEED='2718')
        if checkpoint is not None:
            manifest['input_sha256'] = digest(checkpoint.read_bytes())
            manifest['initial_state'] = {'kind': 'explicit_file'}
        (folder / 'run.json').write_text(json.dumps(manifest))
        (folder / 'energy_diagnostics.txt').write_text(
            '# count mean variance sem_naive sem_block ess tau_int block_size block_count\n'
            '10024 -0.523 0.0004 0.0002 0.00025 6400 0.783125 4 2464\n')
        (folder / 'Energy_out.txt').write_text('-0.523\n')
        (folder / 'var.txt').write_text('0.00025\n')


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        fixture(self.root)
        self.tool = load_tool()

    def mutate_manifest(self, phase, change):
        path = self.root / phase / 'run.json'
        value = json.loads(path.read_text())
        change(value)
        path.write_text(json.dumps(value))

    def test_valid_observations_are_distinct_from_ess(self):
        summary, rows = self.tool.validate_comparison(self.root)
        self.assertEqual(summary['status'], 'passed')
        self.assertEqual(summary['configuration']['observations_per_state'], 10024)
        self.assertEqual(len(rows), 22)
        self.assertEqual(summary['runs']['sr']['final']['ess'], 6400)
        self.assertEqual(summary['evaluations']['initial']['count'], 10024)

    def test_sample_solver_retry_uses_its_own_iteration_limit(self):
        self.mutate_manifest('sr', lambda m: m['settings'].update(
            PBC_SR_SOLVER='sample', PBC_SR_MAXITER='8', PBC_SR_FALLBACK_MAXITER='12'))
        self.tool.validate_comparison(self.root)
        self.mutate_manifest('sr', lambda m: m['settings'].update(PBC_SR_FALLBACK_MAXITER='11'))
        with self.assertRaisesRegex(ValueError, 'invalid CG iteration count'):
            self.tool.validate_comparison(self.root)

    def test_report_accepts_shorter_chains_at_required_global_budget(self):
        self.mutate_manifest('sr', lambda m: (
            m['command'].__setitem__(m['command'].index('-n') + 1, '252'),
            m['settings'].update(PBC_SAMPLES='80')))
        record = self.tool.manifest(self.root / 'sr', 'sr', self.tool.protocol_config({'min_samples': 20000}))
        self.assertEqual(record['observations'], 20160)
        with self.assertRaises(ValueError):
            self.tool.manifest(self.root / 'sr', 'sr', self.tool.protocol_config({'min_samples': 20161}))

    def test_explicit_dc12_protocol_cannot_accept_old_run(self):
        protocol = {'dc': 12, 'sr_step': 0.1, 'min_samples': 20000, 'steps': 10,
                    'seed': 1731, 'evaluation_seed': 2718, 'optimizer': 'both'}
        with self.assertRaisesRegex(ValueError, 'DC'):
            self.tool.validate_comparison(self.root, protocol)
        for folder in self.root.iterdir():
            if not folder.is_dir():
                continue
            self.mutate_manifest(folder.name, lambda m: (
                m['build'].update(DC=12),
                m['command'].__setitem__(m['command'].index('-n') + 1, '112'),
                m['settings'].update(PBC_SR_STEP='0.1')))
            diagnostic = folder / 'energy_diagnostics.txt'
            if diagnostic.exists():
                diagnostic.write_text(diagnostic.read_text().replace('10024 ', '20048 '))
        path = self.root / 'sr' / 'SR_diagnostics.dat'
        lines = []
        for line in path.read_text().splitlines():
            values = line.split(); values[-1] = '0.1'; lines.append(' '.join(values))
        path.write_text('\n'.join(lines) + '\n')
        summary, rows = self.tool.validate_comparison(self.root, protocol)
        self.assertEqual(summary['configuration']['DC'], 12)
        self.assertEqual(summary['configuration']['observations_per_state'], 20048)
        self.assertEqual(summary['configuration']['sr_step'], 0.1)
        protocol['optimizer'] = 'sr'
        summary, rows = self.tool.validate_comparison(self.root, protocol)
        self.assertEqual(set(summary['runs']), {'sr'})
        self.assertEqual(set(summary['evaluations']), {'initial', 'sr'})
        self.assertEqual(len(rows), 11)

    def test_rejects_per_rank_budget_mistaken_for_global_budget(self):
        self.mutate_manifest('sr', lambda m: m['settings'].update(PBC_SAMPLES='100'))
        with self.assertRaisesRegex(ValueError, '10000'):
            self.tool.validate_comparison(self.root)

    def test_rejects_failed_solver_and_above_tolerance_residual(self):
        path = self.root / 'sr' / 'SR_diagnostics.dat'
        original = path.read_text()
        for column, value in ((8, '2'), (10, '1e-6')):
            with self.subTest(column=column):
                lines = original.splitlines()
                values = lines[0].split()
                values[column] = value
                lines[0] = ' '.join(values)
                path.write_text('\n'.join(lines) + '\n')
                with self.assertRaises(ValueError):
                    self.tool.validate_comparison(self.root)

    def test_rejects_endpoint_from_wrong_checkpoint(self):
        self.mutate_manifest('eval_sr_final', lambda m: m.update(input_sha256='0' * 64))
        with self.assertRaisesRegex(ValueError, 'checkpoint'):
            self.tool.validate_comparison(self.root)

    def test_rejects_nonfinite_and_missing_final_state(self):
        path = self.root / 'gradient' / 'gradient_diagnostics.dat'
        original = path.read_text()
        for text in (original.replace('-0.52 ', 'nan ', 1), '\n'.join(original.splitlines()[:-1])):
            with self.subTest(text=text[:15]):
                path.write_text(text)
                with self.assertRaises(ValueError):
                    self.tool.validate_comparison(self.root)

    def test_failed_validation_writes_no_figure_or_success_summary(self):
        self.mutate_manifest('gradient', lambda m: m.update(returncode=2))
        self.assertEqual(self.tool.main(['--root', str(self.root)]), 1)
        self.assertEqual(json.loads((self.root / 'summary.json').read_text())['status'], 'failed')
        self.assertFalse((self.root / 'energy_vs_iteration.png').exists())

    def test_success_produces_plot_and_csv(self):
        self.assertEqual(self.tool.main(['--root', str(self.root)]), 0)
        for name in ('summary.json', 'trajectory.csv', 'energy_vs_iteration.png', 'energy_vs_iteration.pdf'):
            self.assertGreater((self.root / name).stat().st_size, 20)
        self.assertEqual(len((self.root / 'trajectory.csv').read_text().splitlines()), 23)


if __name__ == '__main__':
    unittest.main()

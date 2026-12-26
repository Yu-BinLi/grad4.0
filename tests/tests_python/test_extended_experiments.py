"""Geometry and restart contracts; no physical sampling is run locally."""
import copy
import json
from pathlib import Path
import shutil
import tempfile
import unittest

from test_plot_pbs_comparison import fixture
from tools import pbc_protocol as protocol
from tools import pbs_large_sample as pbs
from tools import plot_pbs_comparison as report


class ExtendedExperimentTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def test_physical_geometry_and_preserved_gradient_schedule(self):
        config = protocol.protocol_config({'lattice_size': 6, 'dc': 20})
        self.assertEqual(protocol.geometry(config['lattice_size']), {'L': 2, 'BASE': 3, 'lattice_size': 6})
        env = pbs.run_environment({}, dict(start_step=10))
        self.assertEqual(env['PBC_GRAD_DECAY_START'], '5')
        for local_state in range(11):
            resumed = float(env['PBC_GRAD_STEP']) * float(env['PBC_GRAD_DECAY']) ** max(0, local_state + 1 - int(env['PBC_GRAD_DECAY_START']))
            original = .003 * .93 ** max(0, local_state + 10 + 1 - 15)
            self.assertAlmostEqual(resumed, original, places=15)

    def test_large_physical_geometry(self):
        for size, depth, terminal in ((8, 3, 2), (12, 3, 3), (16, 4, 2), (24, 4, 3), (32, 5, 2), (48, 5, 3), (64, 6, 2)):
            with self.subTest(size=size):
                config = protocol.protocol_config({'lattice_size': size})
                self.assertEqual(protocol.geometry(config['lattice_size']),
                                 {'L': depth, 'BASE': terminal, 'lattice_size': size})

    def test_rejects_unsupported_geometry_and_negative_offset(self):
        for values in ({'lattice_size': 5}, {'lattice_size': 3}, {'lattice_size': 20}, {'lattice_size': 0}, {'lattice_size': True}, {'start_step': -1}, {'start_step': True}):
            with self.subTest(values=values), self.assertRaises(ValueError):
                protocol.protocol_config(values)

    def test_l6_report_requires_36_site_force_and_cu_tiling(self):
        fixture(self.root)
        config = protocol.protocol_config({'lattice_size': 6, 'dc': 20})
        for path in self.root.glob('*/run.json'):
            value = json.loads(path.read_text())
            value['build'].update(BASE=3, lattice_size=6, DC=20)
            if value['initial_state']['kind'] == 'cluster_update':
                value['initial_state']['conversion']['lattice_size'] = 6
            path.write_text(json.dumps(value))
        path = self.root / 'sr/SR_diagnostics.dat'
        original = path.read_text()
        with self.assertRaisesRegex(ValueError, 'force scale'):
            report.validate_comparison(self.root, config)
        lines = [line.split() for line in original.splitlines()]
        for row in lines:
            row[16] = '36'
        path.write_text('\n'.join(' '.join(row) for row in lines) + '\n')
        summary, _ = report.validate_comparison(self.root, config)
        self.assertEqual(summary['configuration']['lattice_size'], 6)

    def parent(self):
        parent = self.root / 'parent'
        parent.mkdir()
        fixture(parent)
        config = protocol.protocol_config()
        (parent / 'protocol.json').write_text(json.dumps(config))
        summary, _ = report.validate_comparison(parent, config)
        (parent / 'summary.json').write_text(json.dumps(summary))
        return parent

    def test_restart_inputs_are_the_corresponding_parent_endpoints(self):
        parent = self.parent()
        out = self.root / 'child'
        out.mkdir()
        config = protocol.protocol_config({'start_step': 10, 'seed': 5731, 'evaluation_seed': 6718})
        inputs = pbs.prepare_restart(parent, out, config)
        self.assertEqual(inputs['sr'].read_bytes(), (parent / 'sr/Tensor_SR10.dat').read_bytes())
        self.assertEqual(inputs['gradient'].read_bytes(), (parent / 'gradient/tensor10.dat').read_bytes())
        stages = pbs.run_plan(Path('/exe'), None, out, Path('/nodes'), 56, 179, config, restart_inputs=inputs)
        self.assertEqual([s['name'] for s in stages], ['sr', 'gradient', 'eval_sr_initial', 'eval_gradient_initial', 'eval_sr_final', 'eval_gradient_final'])
        for stage in stages:
            self.assertIn('--input', stage['command'])
        self.assertNotEqual(stages[0]['input'], stages[1]['input'])

    def test_restart_rejects_modified_parent_or_wrong_offset(self):
        parent = self.parent()
        out = self.root / 'child'
        out.mkdir()
        with self.assertRaisesRegex(ValueError, 'offset|step'):
            pbs.prepare_restart(parent, out, protocol.protocol_config({'start_step': 9}))
        (parent / 'sr/Tensor_SR10.dat').write_bytes(b'tampered')
        with self.assertRaisesRegex(ValueError, 'checkpoint'):
            pbs.prepare_restart(parent, out, protocol.protocol_config({'start_step': 10}))

    def test_continuation_report_and_reset_schedule_rejection(self):
        parent = self.parent()
        out = self.root / 'child'
        out.mkdir()
        config = protocol.protocol_config({'start_step': 10, 'seed': 5731, 'evaluation_seed': 6718})
        inputs = pbs.prepare_restart(parent, out, config)
        fixture(out)
        for method in ('sr', 'gradient'):
            phase = out / ('eval_' + method + '_initial')
            shutil.copytree(out / 'eval_initial', phase)
            (out / method / protocol.checkpoint(method, 0)).write_bytes(inputs[method].read_bytes())
        shutil.rmtree(out / 'eval_initial')
        for path in out.glob('*/run.json'):
            value = json.loads(path.read_text())
            phase = path.parent.name
            method = value['settings']['PBC_METHOD']
            value['settings'].update(PBC_SEED=str(6718 if method == 'energy' else 5731), PBC_GRAD_DECAY_START='5')
            if phase in ('sr', 'gradient') or phase.endswith('_initial'):
                source_method = phase if method != 'energy' else phase.split('_')[1]
                value['input_sha256'] = report.sha256(inputs[source_method])
                value['initial_state'] = {'kind': 'explicit_file', 'source_sha256': value['input_sha256']}
            path.write_text(json.dumps(value))
        diagnostic = out / 'gradient/gradient_diagnostics.dat'
        rows = [line.split() for line in diagnostic.read_text().splitlines()]
        for row in rows:
            row[-1] = '5731'
            row[-2] = str(.003 * .93 ** max(0, int(row[0]) + 1 - 5))
        diagnostic.write_text('\n'.join(' '.join(row) for row in rows) + '\n')
        summary, measured = report.validate_comparison(out, config)
        self.assertEqual(summary['configuration']['start_step'], 10)
        self.assertEqual([r['global_state'] for r in measured[:11]], list(range(10, 21)))
        self.assertIn('sr_initial', summary['evaluations'])
        value = json.loads((out / 'gradient/run.json').read_text())
        value['settings']['PBC_GRAD_DECAY_START'] = '15'
        (out / 'gradient/run.json').write_text(json.dumps(value))
        with self.assertRaisesRegex(ValueError, 'decay|schedule'):
            report.validate_comparison(out, config)


if __name__ == '__main__':
    unittest.main()

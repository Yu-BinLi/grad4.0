import json
from pathlib import Path
import tempfile
import unittest

from tools.pbs_large_sample import run_plan
from tools.step_throughput import summarize


class TimingTests(unittest.TestCase):
    def test_optimizer_only_binds_cores_and_omits_independent_energy_jobs(self):
        plan = run_plan(Path('/exe'), Path('/cu'), Path('/out'), Path('/nodes'),
                        96, 209, {'optimizer': 'both', 'lattice_size': 24}, optimizer_only=True)
        self.assertEqual([p['name'] for p in plan], ['sr', 'gradient'])
        for stage in plan:
            command = stage['command']
            self.assertEqual(command[command.index('--bind-to') + 1], 'core')

    def test_counts_only_closed_updates_and_excludes_first_step_from_steady_time(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            run = dict(build={'lattice_size': 16}, command=['mpirun', '-n', '72'],
                       settings={'PBC_METHOD': 'gradient', 'PBC_STEP_TIMING': 'true',
                                 'PBC_SAMPLES': '278', 'PBC_STEPS': '2'})
            (root / 'run.json').write_text(json.dumps(run))
            for state in (0, 1, 2):
                (root / ('tensor%d.dat' % state)).write_text('tensor')
            timing = root / 'step_timing.dat'
            timing.write_text('# header\n1 36 10 5 9 8 0 1\n2 24')
            result = summarize(root)
            self.assertEqual(result['completed_updates'], 1)
            self.assertIsNone(result['steady_median_seconds'])
            with timing.open('a') as stream:
                stream.write(' 0 5 9 8 0 1\n')
            self.assertEqual(summarize(root)['steady_median_seconds'], 24)
            (root / 'tensor2.dat').unlink()
            with self.assertRaisesRegex(ValueError, 'Missing closed'):
                summarize(root)

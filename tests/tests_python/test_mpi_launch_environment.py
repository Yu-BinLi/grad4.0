import importlib.util
from pathlib import Path
import unittest


ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('mpi_environment_runner', ROOT / 'tools' / 'run.py')
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


class MpiEnvironmentTests(unittest.TestCase):
    def test_exports_values_to_remote_ranks_and_uses_selected_launcher(self):
        env = {'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1',
               'LD_LIBRARY_PATH': '/job/toolchain:/conda/lib', 'PBC_INPUT': '/input with spaces.dat',
               'PBC_SR_STEP': '0.02', 'UNRELATED_SECRET': 'do-not-export'}
        command = runner.mpi_command('/exe', 56, '/nodes', env,
                                     '/conda/bin/mpirun.real', 'self,vader,tcp')
        self.assertEqual(command[0], '/conda/bin/mpirun.real')
        self.assertEqual(command[command.index('--mca') + 1:command.index('--mca') + 3],
                         ['btl', 'self,vader,tcp'])
        exports = [command[index + 1] for index, token in enumerate(command) if token == '-x']
        self.assertEqual(set(exports), {key + '=' + value for key, value in env.items()
                                       if key != 'UNRELATED_SECRET'})
        self.assertEqual(command[-1], '/exe')


if __name__ == '__main__':
    unittest.main()

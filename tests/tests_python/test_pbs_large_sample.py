import importlib.util
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest import mock


TOOL = Path(__file__).resolve().parents[2] / 'tools' / 'pbs_large_sample.py'
spec = importlib.util.spec_from_file_location('pbs_large_sample', TOOL)
pbs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pbs)


class AllocationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.nodefile = Path(self.temporary.name) / 'nodes'
        self.nodefile.write_text('n07.local\n' * 28 + 'n08.local\n' * 28)
        self.env = {'PBS_JOBID': '12345.head.local', 'PBS_NODEFILE': str(self.nodefile)}

    def test_uses_all_allocated_slots_and_rounds_up(self):
        allocation = pbs.validate_allocation(self.env, 'n07.local')
        self.assertEqual(allocation['ranks'], 56)
        self.assertEqual(pbs.sample_budget(56), (179, 10024))

    def test_rejects_missing_scheduler_and_login_execution(self):
        for env, host in (({}, 'n07'), (self.env, 'head.local'), (self.env, 'cluster3'),
                          (self.env, 'n09.local')):
            with self.subTest(host=host, env=env), self.assertRaises(ValueError):
                pbs.validate_allocation(env, host)

    def test_rejects_management_host_anywhere_in_allocation(self):
        for host in ('head.local', 'cluster2', 'cluster3.local', 'login01', 'localhost'):
            self.nodefile.write_text('n07.local\n' + host + '\n')
            with self.subTest(host=host), self.assertRaises(ValueError):
                pbs.validate_allocation(self.env, 'n07.local')

    def test_rejects_empty_or_malformed_nodefile(self):
        for contents in ('', '\n', 'n07 slots=28\n', 'n07;hostname\n'):
            self.nodefile.write_text(contents)
            with self.subTest(contents=contents), self.assertRaises(ValueError):
                pbs.validate_allocation(self.env, 'n07')

    def test_global_sample_budget_does_not_impose_chain_length(self):
        self.assertEqual(pbs.sample_budget(168), (60, 10080))
        self.assertEqual(pbs.sample_budget(252, 20000), (80, 20160))
        self.assertEqual(pbs.sample_budget(120, 20000), (167, 20040))
        self.assertEqual(pbs.sample_budget(20000, 20000), (1, 20000))

    def test_larger_budget_and_cluster2_management_hosts(self):
        self.assertEqual(pbs.sample_budget(112, 20000), (179, 20048))
        self.assertEqual(pbs.sample_budget(96, 20000), (209, 20064))
        for host in ('gateway', 'mu01', 'io01'):
            self.assertTrue(pbs.management_host(host))


class ProtocolTests(unittest.TestCase):
    def test_dc20_gram_driver_selection(self):
        with mock.patch.object(pbs, 'native_mkl_available', return_value=True):
            for size in (12, 16, 24):
                protocol = {'lattice_size': size, 'dc': 20}
                env = pbs.run_environment({}, protocol)
                self.assertEqual(env['TNSP_SVD_DRIVER'], 'gesvdx-gram')
                self.assertEqual(env['BLAS_BACKEND'], 'mkl-sequential')
                for overrides, expected in (({'BLAS_BACKEND': 'system'}, 'gesvdx'),
                                            ({'TNSP_SVD_DRIVER': 'gesdd'}, 'gesdd')):
                    self.assertEqual(pbs.run_environment(overrides, protocol)['TNSP_SVD_DRIVER'], expected)

    def test_new_protocol_reaches_environment_build_and_plan(self):
        protocol = {'dc': 12, 'sr_step': 0.1, 'min_samples': 20000, 'steps': 10,
                    'seed': 3989, 'evaluation_seed': 4861, 'optimizer': 'sr', 'lattice_size': 16}
        with mock.patch.object(pbs, 'native_mkl_available', return_value=False):
            env = pbs.run_environment({'PBC_SR_STEP': '99'}, protocol)
        self.assertEqual(env['PBC_SR_STEP'], '0.1')
        self.assertEqual(env['PBC_SR_SOLVER'], 'auto')
        self.assertEqual(env['PBC_SR_FALLBACK_MAXITER'], '4000')
        self.assertEqual(env['TNSP_SVD_DRIVER'], 'gesvdx')
        with mock.patch.object(pbs, 'native_mkl_available', return_value=True):
            self.assertEqual(pbs.run_environment({}, protocol)['TNSP_SVD_DRIVER'], 'gesvdx-gram')
            self.assertEqual(pbs.run_environment({'BLAS_BACKEND': 'system'}, protocol)['TNSP_SVD_DRIVER'], 'gesvdx')
        self.assertEqual(pbs.run_environment({'TNSP_SVD_DRIVER': 'gesdd'}, protocol)['TNSP_SVD_DRIVER'], 'gesdd')
        stages = pbs.run_plan(Path('/exe'), Path('/cu'), Path('/out'), Path('/nodes'), 96, 209, protocol)
        self.assertEqual([x['name'] for x in stages], ['sr', 'eval_initial', 'eval_sr_final'])
        self.assertEqual([x['seed'] for x in stages], [3989, 4861, 4861])
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            record = {'allocation': {'ranks': 112}}
            def stage(name, command, *_):
                if name == 'build':
                    self.assertIn('DC=12', command)
                    self.assertIn('L=4', command)
                    self.assertIn('BASE=2', command)
                if name == 'runtime_libraries':
                    (output / 'runtime_libraries.launcher.log').write_text('resolved\n')
            with mock.patch.object(pbs, 'execute_stage', side_effect=stage):
                exe = pbs.prepare_build(output, {}, record, output / 'status.json', protocol)
            self.assertIn('l4-b2-d8-dc12', str(exe))

    def test_runtime_links_precede_probes_without_exposing_old_gcc_libraries(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            env = {}
            record = {'allocation': {'ranks': 28}}
            calls = []

            def stage(name, command, cwd, runtime, *_):
                calls.append(name)
                if name == 'runtime_libraries':
                    (output / 'runtime_libraries.launcher.log').write_text('all libraries resolved\n')

            with mock.patch.object(pbs, 'execute_stage', side_effect=stage):
                pbs.prepare_build(output, env, record, output / 'status.json')
            self.assertEqual(calls[0], 'toolchain_links')
            self.assertNotIn('GNUinstallPATH', env['LD_LIBRARY_PATH'])
            self.assertTrue(env['LD_LIBRARY_PATH'].startswith(str(output / 'toolchain') + ':'))

    def test_clears_inherited_physics_settings(self):
        env = pbs.run_environment({'PBC_INPUT': '/wrong', 'PBC_J2': '99',
                                   'PBC_SR_STEP': '123', 'PATH': '/bin'})
        self.assertNotIn('PBC_INPUT', env)
        self.assertEqual(env['PBC_J2'], '0.5')
        self.assertEqual(env['PBC_SR_STEP'], '0.02')
        self.assertEqual(env['PBC_DUMP_SAMPLES'], 'false')
        self.assertEqual(env['OPENBLAS_NUM_THREADS'], '1')

    def test_each_of_five_runs_uses_full_budget_and_allocation(self):
        stages = pbs.run_plan(Path('/build/pbc_opt'), Path('/cu/input.dat'),
                              Path('/out'), Path('/out/nodes'), 56, 179)
        self.assertEqual([stage['name'] for stage in stages],
                         ['sr', 'gradient', 'eval_initial', 'eval_sr_final', 'eval_gradient_final'])
        for stage in stages:
            command = stage['command']
            self.assertEqual(command[command.index('--ranks') + 1], '56')
            self.assertEqual(command[command.index('--samples') + 1], '179')
            self.assertEqual(command[command.index('--hostfile') + 1], str(Path('/out/nodes')))
            self.assertEqual(command[command.index('--mpirun') + 1], pbs.MPI_LAUNCHER)
            self.assertEqual(command[command.index('--mpi-btl') + 1], 'self,vader,tcp')
            if stage['name'] in ('eval_sr_final', 'eval_gradient_final'):
                self.assertIn('--input', command)
            else:
                self.assertNotIn('--input', command)
        self.assertEqual(stages[0]['input'], str(Path('/cu/input.dat')))
        self.assertEqual(stages[1]['input'], str(Path('/cu/input.dat')))
        self.assertEqual(stages[3]['input'], str(Path('/out/sr/Tensor_SR10.dat')))
        self.assertEqual(stages[4]['input'], str(Path('/out/gradient/tensor10.dat')))
        self.assertEqual(stages[0]['seed'], 1731)
        self.assertEqual(stages[2]['seed'], 2718)

    def test_failed_stage_records_failure_and_stops(self):
        with tempfile.TemporaryDirectory() as directory:
            status_path = Path(directory) / 'status.json'
            record = {'state': 'preparing', 'stages': []}
            with mock.patch.object(pbs, 'call_command', side_effect=RuntimeError('solver failed')):
                with self.assertRaisesRegex(RuntimeError, 'solver failed'):
                    pbs.execute_stage('sr', ['fake'], Path(directory), {}, record, status_path)
            saved = json.loads(status_path.read_text())
            self.assertEqual(saved['state'], 'failed')
            self.assertEqual(saved['stages'][-1]['state'], 'failed')
            self.assertIn('solver failed', saved['error'])

    def test_real_mpi_probe_requires_each_rank_and_single_blas_thread(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            allocation = {'ranks': 2, 'hosts': ['n07.local', 'n08.local']}
            lines = ('MPI_RUNTIME rank=0 host=n07.local blas_threads=1 sum=3 failures=0\n'
                     'MPI_RUNTIME rank=1 host=n08.local blas_threads=1 sum=3 failures=0\n')
            for text, valid in ((lines, True), (lines.splitlines()[0], False),
                                (lines.replace('blas_threads=1', 'blas_threads=56'), False),
                                (lines.replace('n08.local', 'head.local'), False)):
                with self.subTest(text=text):
                    record = {}
                    completed = subprocess.CompletedProcess([], 0, stdout=text, stderr='')
                    with mock.patch.object(pbs.subprocess, 'run', return_value=completed) as launch:
                        arguments = (allocation, output / 'nodes', output, {}, record,
                                     output / 'status.json', output / 'pbc_opt')
                        if valid:
                            pbs.probe_rank_hosts(*arguments)
                            self.assertEqual(record['rank_hosts'], allocation['hosts'])
                        else:
                            with self.assertRaises(RuntimeError):
                                pbs.probe_rank_hosts(*arguments)
                    command = launch.call_args[0][0]
                    self.assertIn(str(output / 'test_mpi_runtime'), command)
                    self.assertNotIn('hostname', command)

    def test_guard_precedes_build(self):
        with mock.patch.object(pbs, 'validate_allocation', side_effect=ValueError('no allocation')):
            with mock.patch.object(pbs, 'prepare_build') as build:
                self.assertEqual(pbs.main(['--prepare-only']), 2)
                build.assert_not_called()

    def test_prepare_only_builds_and_probes_without_sampling(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'makefile').write_text('fake')
            (root / 'make.inc').write_text('FC=mpif90\n')
            (root / 'tools').mkdir()
            nodes = root / 'nodes'
            nodes.write_text('n07.local\n' * 28)
            env = {'PBS_JOBID': '123.head.local', 'PBS_NODEFILE': str(nodes),
                   'HOME': str(root), 'USERPROFILE': str(root)}
            config = {'L': 2, 'BASE': 2, 'D': 8, 'DC': 10, 'lattice_size': 4}
            runner = mock.Mock()
            runner.read_build_config.return_value = config
            with mock.patch.object(pbs, 'ROOT', root), mock.patch.dict(pbs.os.environ, env, clear=True), \
                    mock.patch.object(pbs.socket, 'gethostname', return_value='n07.local'), \
                    mock.patch.object(pbs, 'prepare_build', return_value=root / 'fakeexe') as build, \
                    mock.patch.object(pbs, 'probe_rank_hosts') as probe, \
                    mock.patch.object(pbs, 'load_runner', return_value=runner), \
                    mock.patch.object(pbs, 'run_plan') as plan:
                self.assertEqual(pbs.main(['--prepare-only']), 0)
                build.assert_called_once()
                probe.assert_called_once()
                plan.assert_not_called()
                runner.resolve_initial_input.assert_not_called()
            record = json.loads(next((root / 'results').glob('*/status.json')).read_text())
            self.assertEqual(record['state'], 'complete')
            self.assertTrue(record['prepare_only'])
            self.assertEqual(record['allocated_nodefile_sha256'], pbs.file_sha256(nodes))
            self.assertEqual(record['make_include']['sha256'], pbs.file_sha256(root / 'make.inc'))


if __name__ == '__main__':
    unittest.main()

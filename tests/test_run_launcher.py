"""Launcher provenance/cache regressions; no optimizer or MPI job is executed."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class LauncherTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        spec = importlib.util.spec_from_file_location('launcher_under_test', ROOT / 'tools' / 'run.py')
        self.launcher = importlib.util.module_from_spec(spec)
        # The old script parses CLI arguments on import and rejects absent --input.
        with patch.object(sys, 'argv', ['run.py', '--exe', sys.executable]):
            spec.loader.exec_module(self.launcher)
        self.exe = self.root / 'build' / 'pbc_opt'
        self.exe.parent.mkdir()
        self.exe.write_bytes(b'not an optimizer: launcher tests must not execute this file\n')
        self.flags = self.exe.with_name('flags.txt')
        self.flags.write_text('mpif90 -cpp -DPBC_D=2 -DPBC_L=2 -DPBC_BASE=2 -DPBC_DC=16 -O2\n')
        self.build_metadata = Path(str(self.exe) + '.build.json')
        self.bind_build_record()
        self.catalog = self.root / 'inputs' / 'cluster_update' / 'catalog.json'
        self.catalog.parent.mkdir(parents=True)
        self.source = self.root / '2x2J2=0.5D=2conv.dat'
        self.source.write_bytes(b'catalog source fixture\n')
        self.source_hash = digest(self.source)
        self.catalog.write_text(json.dumps({'coupling_ratio': 0.5, 'sources': [
            {'D': 2, 'source': str(self.source), 'sha256': self.source_hash}]}))
        self.output = self.catalog.parent / 'generated' / ('D2_L4_' + self.source_hash[:12] + '.dat')
        self.output.parent.mkdir()
        self.output.write_bytes(b'prepared Tensor fixture whose cache bytes are checked\n')
        self.metadata = Path(str(self.output) + '.metadata.json')
        self.record = {
            'source_D': 2, 'target_D': 2, 'source_sha256': self.source_hash,
            'source_size': self.source.stat().st_size, 'source_path': str(self.source),
            'lattice_size': 4, 'output_sha256': digest(self.output),
            'output_size': self.output.stat().st_size, 'output_path': str(self.output),
            'J2_over_J1': 0.5,
        }
        self.write_metadata()

    def write_metadata(self):
        self.metadata.write_text(json.dumps(self.record))

    def bind_build_record(self, D=2, L=2, BASE=2, size=4, DC=16):
        # Represent a completed link, with independent literal configuration values.
        timestamp = self.flags.stat().st_mtime_ns + 1000000
        os.utime(self.exe, ns=(timestamp, timestamp))
        record = {
            'schema_version': 1, 'executable_path': str(self.exe), 'executable_sha256': digest(self.exe),
            'flags_path': str(self.flags), 'flags_sha256': digest(self.flags),
            'D': D, 'L': L, 'BASE': BASE, 'lattice_size': size,
        }
        if DC is not None:
            record['DC'] = DC
        self.build_metadata.write_text(json.dumps(record))

    def resolve(self, explicit=None):
        return self.launcher.resolve_initial_input(self.exe, explicit, self.catalog)

    def test_compiled_flags_determine_D_and_physical_lattice_without_execution(self):
        self.flags.write_text('mpif90 -DPBC_L=3 -DPBC_BASE=2 -DPBC_D=8 -DPBC_DC=12\n')
        self.bind_build_record(D=8, L=3, size=8, DC=12)
        with patch.object(subprocess, 'run', side_effect=AssertionError('configuration must not execute a program')):
            config = self.launcher.read_build_config(self.exe)
        self.assertEqual((config['D'], config['L'], config['BASE'], config['lattice_size']), (8, 3, 2, 8))

    def test_valid_cache_is_reused_and_records_CU_provenance(self):
        original = self.output.read_bytes()
        path, provenance, config = self.resolve()
        self.assertEqual(path, self.output)
        self.assertEqual(self.output.read_bytes(), original)
        self.assertEqual(provenance['kind'], 'cluster_update')
        self.assertEqual(provenance['conversion']['source_sha256'], self.source_hash)
        self.assertEqual(config['lattice_size'], 4)

    def test_missing_compiled_D_in_catalog_is_rejected(self):
        self.flags.write_text('mpif90 -DPBC_L=2 -DPBC_BASE=2 -DPBC_D=8\n')
        self.bind_build_record(D=8, DC=None)
        with self.assertRaisesRegex(ValueError, 'D=8'):
            self.resolve()

    def test_source_hash_mismatch_is_rejected_even_with_a_prepared_cache(self):
        self.source.write_bytes(b'changed CU source\n')
        with self.assertRaisesRegex(ValueError, 'source.*SHA|source.*sha|source.*hash'):
            self.resolve()

    def test_corrupt_output_is_rejected_without_overwriting_it(self):
        corrupt = b'tampered canonical Tensor data\n'
        self.output.write_bytes(corrupt)
        with self.assertRaisesRegex(ValueError, 'cache|prepared|output'):
            self.resolve()
        self.assertEqual(self.output.read_bytes(), corrupt)

    def test_wrong_D_or_source_size_in_metadata_is_rejected(self):
        for key, bad_value in (('source_D', 8), ('target_D', 8), ('source_size', 999999)):
            with self.subTest(field=key):
                original = self.record[key]
                self.record[key] = bad_value
                self.write_metadata()
                with self.assertRaisesRegex(ValueError, 'cache|metadata|prepared'):
                    self.resolve()
                self.record[key] = original
        self.write_metadata()

    def test_partial_cache_is_rejected_and_preserved(self):
        self.metadata.unlink()
        with self.assertRaisesRegex(ValueError, 'cache|metadata|prepared'):
            self.resolve()
        self.assertTrue(self.output.is_file())

    def test_conflicting_compiled_flags_are_rejected(self):
        self.flags.write_text('mpif90 -DPBC_L=2 -DPBC_BASE=2 -DPBC_D=2 -DPBC_D=8\n')
        with self.assertRaisesRegex(ValueError, 'PBC_D|conflict|ambiguous'):
            self.resolve()

    def test_explicit_input_does_not_require_CU_catalog_or_build_flags(self):
        self.flags.unlink()
        self.catalog.unlink()
        explicit = self.root / 'chosen.dat'
        explicit.write_bytes(b'explicit input remains supported\n')
        path, provenance, config = self.resolve(explicit)
        self.assertEqual(path, explicit)
        self.assertEqual(provenance['kind'], 'explicit_file')
        self.assertIsNone(config)

    def test_main_records_resolved_input_and_provenance_in_run_json(self):
        result_directory = self.root / 'result'
        with patch.object(self.launcher, 'DEFAULT_CU_CATALOG', self.catalog):
            with patch.object(subprocess, 'run', return_value=subprocess.CompletedProcess([], 0)):
                code = self.launcher.main(['--exe', str(self.exe), '--out', str(result_directory), '--steps', '0'])
        self.assertEqual(code, 0)
        manifest = json.loads((result_directory / 'run.json').read_text())
        self.assertEqual(manifest['input'], str(self.output))
        self.assertEqual(manifest['input_sha256'], digest(self.output))
        self.assertEqual(manifest['initial_state']['kind'], 'cluster_update')
        self.assertEqual(manifest['initial_state']['conversion']['source_D'], 2)
        self.assertEqual(manifest['settings']['PBC_INPUT'], str(self.output))

    def test_missing_cache_uses_real_converter_and_then_reuses_identical_output(self):
        fixture = ROOT / 'tests' / 'tests_python' / 'data' / '2x2J2=0.5D=2conv.dat'
        self.output.unlink()
        self.metadata.unlink()
        self.source.write_bytes(fixture.read_bytes())
        source_before = self.source.read_bytes()
        source_hash = digest(self.source)
        self.catalog.write_text(json.dumps({'coupling_ratio': 0.5, 'sources': [
            {'D': 2, 'source': str(self.source), 'sha256': source_hash}]}))
        with patch.object(subprocess, 'run', side_effect=AssertionError('preparation must not execute an optimizer')):
            path, provenance, config = self.resolve()
        self.assertEqual(path.name, 'D2_L4_' + source_hash[:12] + '.dat')
        self.assertEqual(path.read_bytes().count(b'***END***'), 16)
        self.assertEqual(provenance['conversion']['target_D'], config['D'])
        self.assertEqual(self.source.read_bytes(), source_before)
        output_before, metadata_before = path.read_bytes(), Path(str(path) + '.metadata.json').read_bytes()
        again, unused_provenance, unused_config = self.resolve()
        self.assertEqual(again, path)
        self.assertEqual(path.read_bytes(), output_before)
        self.assertEqual(Path(str(path) + '.metadata.json').read_bytes(), metadata_before)

    def test_cache_metadata_source_hash_lattice_and_output_size_are_checked(self):
        for key, bad_value in (('source_sha256', 'f' * 64), ('lattice_size', 8), ('output_size', 1)):
            with self.subTest(field=key):
                original = self.record[key]
                self.record[key] = bad_value
                self.write_metadata()
                with self.assertRaisesRegex(ValueError, 'cache|metadata|prepared'):
                    self.resolve()
                self.record[key] = original
        self.write_metadata()

    def test_changed_executable_or_flags_cannot_reuse_a_build_record(self):
        original = self.exe.read_bytes()
        self.exe.write_bytes(b'different executable bytes\n')
        with self.assertRaisesRegex(ValueError, 'build|executable|SHA'):
            self.resolve()
        self.exe.write_bytes(original)
        self.flags.write_text('mpif90 -DPBC_L=2 -DPBC_BASE=2 -DPBC_D=2 -O0\n')
        with self.assertRaisesRegex(ValueError, 'build|flags|SHA'):
            self.resolve()

    def test_absent_or_wrong_build_metadata_is_rejected_before_CU_selection(self):
        build_record = json.loads(self.build_metadata.read_text())
        build_record['D'] = 8
        self.build_metadata.write_text(json.dumps(build_record))
        with self.assertRaisesRegex(ValueError, 'build|metadata|PBC_D'):
            self.resolve()
        self.build_metadata.unlink()
        with self.assertRaisesRegex(ValueError, 'build|metadata|make'):
            self.resolve()

    def test_actual_post_link_helper_record_is_accepted_by_the_launcher(self):
        result = subprocess.run([sys.executable, str(ROOT / 'tools' / 'write_build_metadata.py'),
                                 '--exe', str(self.exe), '--flags', str(self.flags)],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        path, provenance, config = self.resolve()
        self.assertEqual(path, self.output)
        self.assertEqual(config['D'], 2)
        self.assertEqual(config['executable_sha256'], digest(self.exe))
        self.assertEqual(provenance['kind'], 'cluster_update')

    def test_dangling_cache_symlink_cannot_redirect_conversion_outside_generated_directory(self):
        fixture = ROOT / 'tests' / 'tests_python' / 'data' / '2x2J2=0.5D=2conv.dat'
        self.output.unlink()
        self.metadata.unlink()
        self.source.write_bytes(fixture.read_bytes())
        source_hash = digest(self.source)
        self.catalog.write_text(json.dumps({'coupling_ratio': 0.5, 'sources': [
            {'D': 2, 'source': str(self.source), 'sha256': source_hash}]}))
        output = self.output.parent / ('D2_L4_' + source_hash[:12] + '.dat')
        outside = self.root / 'outside-generated.dat'
        try:
            output.symlink_to(outside)
        except OSError as error:
            self.skipTest('Creating symlinks requires platform permission: ' + str(error))
        with self.assertRaisesRegex(ValueError, 'symlink|cache'):
            self.resolve()
        self.assertFalse(outside.exists())

    def test_generated_directory_symlink_cannot_redirect_conversion(self):
        fixture = ROOT / 'tests' / 'tests_python' / 'data' / '2x2J2=0.5D=2conv.dat'
        self.output.unlink()
        self.metadata.unlink()
        generated = self.output.parent
        generated.rmdir()
        outside = self.root / 'outside-generated'
        outside.mkdir()
        try:
            generated.symlink_to(outside, target_is_directory=True)
        except OSError as error:
            self.skipTest('Creating symlinks requires platform permission: ' + str(error))
        self.source.write_bytes(fixture.read_bytes())
        source_hash = digest(self.source)
        self.catalog.write_text(json.dumps({'coupling_ratio': 0.5, 'sources': [
            {'D': 2, 'source': str(self.source), 'sha256': source_hash}]}))
        with self.assertRaisesRegex(ValueError, 'symlink|cache'):
            self.resolve()
        self.assertEqual(list(outside.iterdir()), [])


if __name__ == '__main__':
    unittest.main()

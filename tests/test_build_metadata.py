"""Post-link record tests use real files and never execute the fake binary."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
TOOL = ROOT / 'tools' / 'write_build_metadata.py'


class BuildMetadataTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.flags = self.directory / 'flags.txt'
        self.flags.write_text('mpif90 -DPBC_D=8 -DPBC_L=2 -DPBC_BASE=2 -DPBC_DC=12 -O2\n')
        self.exe = self.directory / 'pbc_opt'
        self.exe.write_bytes(b'not executable; dimension inference must only read files\n')
        timestamp = self.flags.stat().st_mtime_ns + 1000000
        os.utime(self.exe, ns=(timestamp, timestamp))
        self.output = Path(str(self.exe) + '.build.json')

    def invoke(self):
        return subprocess.run([sys.executable, str(TOOL), '--exe', str(self.exe), '--flags', str(self.flags)],
                              capture_output=True, text=True)

    def test_post_link_record_binds_configuration_and_both_hashes(self):
        result = self.invoke()
        self.assertEqual(result.returncode, 0, result.stderr)
        record = json.loads(self.output.read_text())
        self.assertEqual((record['D'], record['L'], record['BASE'], record['lattice_size'], record['DC']),
                         (8, 2, 2, 4, 12))
        self.assertEqual(record['executable_sha256'], hashlib.sha256(self.exe.read_bytes()).hexdigest())
        self.assertEqual(record['flags_sha256'], hashlib.sha256(self.flags.read_bytes()).hexdigest())

    def test_stale_binary_cannot_be_bound_to_new_flags(self):
        self.assertEqual(self.invoke().returncode, 0)
        before = self.output.read_bytes()
        timestamp = self.exe.stat().st_mtime_ns + 1000000
        self.flags.write_text('mpif90 -DPBC_D=2 -DPBC_L=2 -DPBC_BASE=2\n')
        os.utime(self.flags, ns=(timestamp, timestamp))
        result = self.invoke()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('newer', result.stderr.lower())
        self.assertEqual(self.output.read_bytes(), before)


if __name__ == '__main__':
    unittest.main()

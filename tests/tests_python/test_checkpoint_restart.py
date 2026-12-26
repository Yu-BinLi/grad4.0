import json
from pathlib import Path
import shutil
import tempfile
import unittest

from tools.checkpoint_restart import snapshot, validate_snapshot, sha
from tools.pbc_restart import prepare_restart, validate_restart
from tools.pbc_protocol import protocol_config

ROOT = Path(__file__).resolve().parents[2]
EVIDENCE = ROOT / 'docs/chain-reuse-20261118/completed-119072/chain/sr'


@unittest.skipUnless((EVIDENCE / 'Tensor_SR1.dat').is_file(), 'Requires the optional local checkpoint fixture')
class CheckpointRestartTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.parent = self.root / 'parent'
        (self.parent / 'sr').mkdir(parents=True)
        self.protocol = protocol_config(dict(lattice_size=4, dc=16, sr_step=.1, optimizer='sr', steps=2))
        self.build = dict(lattice_size=4, D=2, DC=16)
        (self.parent / 'protocol.json').write_text(json.dumps(self.protocol))
        run = {'build': self.build, 'settings': dict(PBC_METHOD='sr', PBC_J2='0.5', PBC_SR_ENERGY='total',
               PBC_SR_SHIFT='.001', PBC_SR_STEP='.1', PBC_SR_RTOL='1e-8', PBC_SR_ATOL='1e-12')}
        (self.parent / 'sr/run.json').write_text(json.dumps(run))
        for name in ('Tensor_SR1.dat', 'SR_diagnostics.dat'):
            shutil.copyfile(EVIDENCE / name, self.parent / 'sr' / name)
        self.saved = self.root / 'snapshot'
        snapshot(self.parent, self.saved, 1)
        self.next_protocol = dict(self.protocol, start_step=1)

    def rewrite_hash(self, name):
        path = self.saved / 'checkpoint_restart.json'
        record = json.loads(path.read_text())
        record['sha256'][name] = sha(self.saved / name)
        path.write_text(json.dumps(record))

    def test_checkpoint_only_roundtrip_without_completed_parent_report(self):
        self.assertFalse((self.parent / 'summary.json').exists())
        out = self.root / 'run';out.mkdir()
        inputs = prepare_restart(self.saved, out, self.next_protocol, build=self.build)
        result = validate_restart(out, self.next_protocol)
        self.assertEqual(result['parent_end_step'], 1)
        self.assertEqual(sha(inputs['sr']), sha(EVIDENCE / 'Tensor_SR1.dat'))
        self.assertEqual(result['kind'], 'sr_checkpoint_only')

    def test_rejects_changed_input_after_preparation(self):
        out = self.root / 'run';out.mkdir()
        inputs = prepare_restart(self.saved, out, self.next_protocol, build=self.build)
        inputs['sr'].write_text('truncated')
        with self.assertRaises(ValueError):validate_restart(out, self.next_protocol)

    def test_rejects_truncated_checkpoint_even_with_matching_hash(self):
        p = self.saved / 'checkpoint.dat';p.write_bytes(p.read_bytes()[:-100])
        self.rewrite_hash('checkpoint.dat')
        with self.assertRaises(ValueError):validate_snapshot(self.saved)

    def test_rejects_missing_update_proof(self):
        (self.saved / 'parent_diagnostics.dat').write_text('# no measurements\n')
        self.rewrite_hash('parent_diagnostics.dat')
        with self.assertRaisesRegex(ValueError, 'Missing'):validate_snapshot(self.saved)

    def test_rejects_failed_solver_and_bad_true_residual(self):
        p = self.saved / 'parent_diagnostics.dat';original=p.read_text()
        for index, value in ((8, '2'), (10, '1.0')):
            rows=original.splitlines();fields=rows[-1].split();fields[index]=value
            rows[-1]=' '.join(fields);p.write_text('\n'.join(rows)+'\n');self.rewrite_hash('parent_diagnostics.dat')
            with self.assertRaises(ValueError):validate_snapshot(self.saved)

    def test_rejects_wrong_method_step_shape_or_alpha(self):
        for key,value in (('optimizer','gradient'),('start_step',2),('lattice_size',6),('dc',20),('sr_step',.2)):
            with self.subTest(key=key),self.assertRaises(ValueError):
                validate_snapshot(self.saved,dict(self.next_protocol,**{key:value}))
        with self.assertRaisesRegex(ValueError,'build mismatch'):
            validate_snapshot(self.saved,self.next_protocol,dict(self.build,D=8))


if __name__ == '__main__':
    unittest.main()

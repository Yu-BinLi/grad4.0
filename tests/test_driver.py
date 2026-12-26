#!/usr/bin/env python3
"""Exercise real optimizer entrypoints, checkpoint alignment, seeding and collision safety."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

parser=argparse.ArgumentParser()
parser.add_argument('--build',type=Path,required=True)
parser.add_argument('--ranks',type=int,default=2)
parser.add_argument('--samples',type=int,default=8)
parser.add_argument('--results',type=Path,default=Path('results'))
args=parser.parse_args()
build=args.build.resolve()
args.results.mkdir(exist_ok=True)
root=Path(tempfile.mkdtemp(prefix='driver-',dir=args.results.resolve()))
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',
         PBC_STEPS='2',PBC_SAMPLES=str(args.samples),PBC_SEED='1729',PBC_THERMAL_SWEEPS='2',
         PBC_SR_ENERGY='total',PBC_SR_STEP='0.02',PBC_DUMP_SAMPLES='false')

def execute(binary,directory,settings,ranks=args.ranks,success=True):
    command=['mpirun','--mca','btl','self,tcp','--bind-to','none','-n',str(ranks),str(build/binary)]
    result=subprocess.run(command,cwd=directory,env=settings,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120)
    (directory/(binary+'.log')).write_text(result.stdout)
    if success and result.returncode:
        raise AssertionError(f'{directory}: exit {result.returncode}\n{result.stdout}')
    return result

execute('write_fixture',root,env,ranks=1)
env['PBC_INPUT']=str(root/'fixture.dat')
# An exhausted solver must preserve measured state 0 and signal a failed run.
failed_dir=root/'sr-maxiter'
failed_dir.mkdir()
failed=execute('pbc_opt',failed_dir,dict(env,PBC_METHOD='sr',PBC_STEPS='1',PBC_SR_MAXITER='0'),success=False)
assert failed.returncode!=0,'failed SR solve must return a nonzero process status'
assert (failed_dir/'Tensor_SR0.dat').read_bytes()==(root/'fixture.dat').read_bytes()
assert not (failed_dir/'Tensor_SR1.dat').exists(),'failed SR solve must not update tensors'
for method in ('sr','gradient'):
    replicas=[]
    for repeat in range(2):
        directory=root/f'{method}-{repeat}'
        directory.mkdir()
        settings=dict(env,PBC_METHOD=method)
        execute('pbc_opt',directory,settings)
        log='SR_E.dat' if method=='sr' else 'gradE.txt'
        rows=[line.split() for line in (directory/log).read_text().splitlines() if line.strip() and not line.startswith('#')]
        assert [int(row[0]) for row in rows]==[0,1,2],rows
        prefix='Tensor_SR' if method=='sr' else 'tensor'
        checkpoints=[directory/f'{prefix}{i}.dat' for i in range(3)]
        assert all(path.stat().st_size>0 for path in checkpoints)
        assert checkpoints[0].read_bytes()==(root/'fixture.dat').read_bytes(),'initial measured checkpoint changed'
        assert not list(directory.glob('*output_rank*')),'sample dumps should be opt-in'
        replicas.append((directory/log).read_bytes())
        before={path.name:hashlib.sha256(path.read_bytes()).hexdigest() for path in checkpoints}
        failed=execute('pbc_opt',directory,settings,success=False)
        assert failed.returncode!=0,'existing results must not be overwritten'
        assert before=={path.name:hashlib.sha256(path.read_bytes()).hexdigest() for path in checkpoints}
        reread=root/f'{method}-{repeat}-reread'
        reread.mkdir()
        execute('pbc_opt',reread,dict(settings,PBC_INPUT=str(checkpoints[-1]),PBC_STEPS='0'))
    assert replicas[0]==replicas[1],f'{method}: fixed-seed measurements differ'

# Independent energy remeasurement must obey the same fixed master seed.
energy_logs=[]
for repeat in range(2):
    directory=root/f'energy-{repeat}'
    directory.mkdir()
    execute('pbc_opt',directory,dict(env,PBC_METHOD='energy'))
    energy_logs.append((directory/'Energy_out.txt').read_bytes())
assert energy_logs[0]==energy_logs[1],'energy: fixed-seed measurements differ'
(root/'summary.json').write_text(json.dumps({'status':'PASS','ranks':args.ranks,'tests':['checkpoint_state_alignment','collision_safety','readback','fixed_seed']},indent=2)+'\n')
print('PASS optimizer drivers:',root)

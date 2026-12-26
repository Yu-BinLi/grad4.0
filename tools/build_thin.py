"""Build TNSP from a private archive on a PBS node. No changes to the installed library."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import prepare_tensor_library as baseline


def once(text, key, value):
    if text.count(key) != 1:
        raise ValueError('Unexpected TData format: '+key)
    return text.replace(key, value, 1)


def generate(text, fast, profile):
    text, _ = baseline.patch_source(text, 'gesvdx-gram-native-view')
    start = text.index('subroutine SVD_TData_routine(')
    stop = text.index('end subroutine',start)
    sub = text[start:stop]
    pre = """
        integer :: reject,selected_cut
        integer(8) :: pbc_tick0,pbc_tick1,pbc_rate,pbc_tick2
        real(8) :: pbc_attempt
        selected_cut=0
        if(present(cut)) selected_cut=min(cut,min_MN)
        reject=-1
        pbc_attempt=0d0
"""
    if profile:
        pre += """
        call system_clock(pbc_tick0,pbc_rate)
"""
    record = """
        call system_clock(pbc_tick2)
        call pbc_cost(m,n,selected_cut,reject,dble(pbc_tick2-pbc_tick0)/dble(pbc_rate),pbc_attempt)
""" if profile else ''
    if fast:
        # Only the k^2 by k^2, k^2 by k*d^2, k^2 by k^3 families enter.
        # Cutoff-free, other precision, and unusual shapes use the old driver.
        pre += """
        if(indata%classType==3.and.selected_cut>=16.and.selected_cut<=64) then
            cut2=selected_cut
            max_MN=max(m,n)
            if(min_MN==cut2*cut2.and.max_MN>=min_MN.and.max_MN<=cut2**3) then
                i=nint(sqrt(dble(max_MN)/dble(cut2)))
                if(max_MN==min_MN.or.max_MN==cut2*i*i) then
                    call pbc_thin_gram(m,n,cut2,indata%ddata,S%ddata,U%ddata,V%ddata,reject)
"""
        if profile:
            pre += """
                    call system_clock(pbc_tick1)
                    pbc_attempt=dble(pbc_tick1-pbc_tick0)/dble(pbc_rate)
"""
        pre += """
                    if(reject==0) then
                        if(present(info)) info=0
""" + record + """
                        return
                    endif
                endif
            endif
        endif
"""
        # A failed k=20 attempt must not repeat the same Gram decomposition.
        sub = once(sub,'(min_MN==400.and.cut2==20.and.', '(reject<0.and.min_MN==400.and.cut2==20.and.')
        # DRW is only used in the complex paths. It is not a DGESDD work array.
        lo = sub.index('case(3)')
        hi = sub.index('case(2)',lo)
        real = sub[lo:hi]
        real = once(real, 'min_MN*n+rwdim+min_MN','min_MN*n+min_MN')
        real = once(real,'call WorkingMemory%get_memory(drw,rwdim)','! No complex scratch on the real path.')
        sub = sub[:lo]+real+sub[hi:]
    sub = once(sub,'call WorkingMemory%check()',pre+'        call WorkingMemory%check()')
    sub = once(sub,'call WorkingMemory%free()','call WorkingMemory%free()'+record)
    out = text[:start]+sub+text[stop:]
    if fast:
        out+='\n'+(HERE/'thin_gram.f90').read_text()+'\n'
    if profile:
        out+='\n'+(HERE/'cost.f90').read_text()+'\n'
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('mode', choices=['legacy','thin'])
    parser.add_argument('out',type=Path)
    parser.add_argument('--profile',action='store_true')
    args=parser.parse_args()
    if not os.environ.get('PBS_JOBID'):
        raise RuntimeError('Use qsub')
    sys.path.insert(0,str(HERE.parent))
    from tools.pbs_large_sample import validate_allocation
    validate_allocation()
    src=Path(os.environ.get('TNSP_TDATA', Path.home()/'installGNU/TNSP/TNSP/src/Tensor-3.1/TData.f90'))
    installed=Path(os.environ.get('TNSP_INSTALLED', Path.home()/'installGNU/libTNSP/libTensor-3.1'))
    sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    for module in installed.glob('*.mod'):
        shutil.copy2(module,out/module.name)
    (out/'TData.f90').write_text(generate(src.read_text(),args.mode=='thin',args.profile))
    lib=out/'libTensor-3.1.a'
    shutil.copy2(installed/lib.name,lib)
    subprocess.run(['mpif90','-O2','-fallow-argument-mismatch','-ffree-line-length-none','-I'+str(installed),
                    '-J.', '-c','TData.f90','-o','TData.o'],cwd=out,check=True)
    subprocess.run(['ar','rcs',lib.name,'TData.o'],cwd=out,check=True)
    (out/'provenance.json').write_text(json.dumps(dict(mode=args.mode,profile=args.profile,
        pbs=os.environ['PBS_JOBID'],input=sha(src),generated=sha(out/'TData.f90'),library=sha(lib)),indent=2))


if __name__=='__main__':
    main()

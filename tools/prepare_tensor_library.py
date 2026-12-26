#!/usr/bin/env python3
"""Prepare an isolated TNSP 3.1 copy, with an optional real8 SVD driver.

The installed library is never modified. DGESVD('S','S') needs at least
max(1,3*min(M,N)+max(M,N),5*min(M,N)); the original expression gives 4 for 1x1.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess


DRIVERS = ('gesvd', 'gesdd', 'gesvdx', 'gesvdx-gram', 'gesvdx-gram-native',
           'gesvdx-gram-native-view')


def patch_rectangular_svd(text, square_gram=False, native_gram=False, read_only_gram=False):
    marker = 'subroutine SVD_TData_routine('
    first = text.find(marker)
    end = text.find('end subroutine', first)
    if first < 0 or end < 0:
        raise ValueError('Missing TNSP SVD routine')
    routine = text[first:end]
    # TNSP passes this status through LAPACK and reads it in the calling Tensor routine.
    routine = routine.replace('integer,intent(in),optional::cut,info',
                              'integer,intent(in),optional::cut\n        integer,intent(out),optional::info')
    declaration = 'integer::totallengthofmemory'
    full = "call DGESDD('S',m,n,ddata,m,sdata8,uddata,m,vddata,min_MN,dWORK,lw,iw,INFO)"
    if routine.count(declaration) != 1 or routine.count(full) != 1:
        raise ValueError('Unexpected TNSP truncated real8 SVD branch')
    routine = routine.replace(declaration, declaration + """
        integer :: num_found
        integer, allocatable :: partial_iwork(:)
        real*8, allocatable :: partial_work(:)
        real*8 :: partial_query(1)
        logical :: partial_ok""")
    # Inspect one extra singular value. A tie at the cutoff admits different
    # retained subspaces, so use the original driver in that case.
    truncated = """partial_ok=.false.
                    if(cut2>0.and.min_MN>=64.and.max_MN>=4*min_MN.and.cut2<=min_MN/4) then
                        allocate(partial_iwork(12*min_MN))
                        call DGESVDX('V','V','I',m,n,ddata,m,0d0,0d0,1,cut2+1,num_found, &
                            sdata8,uddata,m,vddata,min_MN,partial_query,-1,partial_iwork,INFO)
                        if(INFO==0) then
                            allocate(partial_work(max(1,ceiling(partial_query(1)))))
                            call DGESVDX('V','V','I',m,n,ddata,m,0d0,0d0,1,cut2+1,num_found, &
                                sdata8,uddata,m,vddata,min_MN,partial_work,size(partial_work),partial_iwork,INFO)
                            if(INFO==0.and.num_found==cut2+1) then
                                partial_ok=sdata8(cut2)-sdata8(cut2+1)>64d0*epsilon(1d0)*sdata8(1)
                            endif
                            deallocate(partial_work)
                        endif
                        deallocate(partial_iwork)
                        if(.not.partial_ok) call dcopy(length,indata%ddata,1,ddata,1)
                    endif
                    if(.not.partial_ok) """ + full
    if square_gram:
        truncated = truncated.replace('partial_ok=.false.', """partial_ok=.false.
                    if((min_MN==144.and.cut2==12.and. &
                        (max_MN==144.or.max_MN==768.or.max_MN==1728)).or. &
                       (min_MN==400.and.cut2==20.and. &
                        (max_MN==400.or.max_MN==1620.or.max_MN==8000))) then
                        call pbc_gram_factors(m,n,cut2,ddata,sdata8,uddata,vddata,partial_ok,INFO)
                    endif""")
        truncated = truncated.replace('if(cut2>0.and.min_MN', 'if(.not.partial_ok.and.cut2>0.and.min_MN')
    if read_only_gram:
        # Gram reads the contiguous input without destroying it. Only LAPACK's
        # destructive fallback or the full SVD requires a private copy.
        original = 'call dcopy (length, indata%ddata, 1, ddata, 1)'
        gram = 'call pbc_gram_factors(m,n,cut2,ddata,'
        if routine.count(original) != 1 or truncated.count(gram) != 1:
            raise ValueError('Unexpected TNSP real8 input copy or Gram call')
        routine = routine.replace(original, 'if(.not.present(cut)) '+original)
        truncated = truncated.replace(gram, 'call pbc_gram_factors(m,n,cut2,indata%ddata,')
        entry = 'if(.not.partial_ok.and.cut2>0.and.min_MN'
        if truncated.count(entry) != 1:
            raise ValueError('Unexpected partial SVD fallback')
        truncated = truncated.replace(entry, 'if(.not.partial_ok) '+original+'\n                    '+entry)
    text = text[:first] + routine.replace(full, truncated) + text[end:]
    if square_gram:
        factors = Path(__file__).with_name('square_factors.f90').read_text()
        if native_gram:
            declaration = 'subroutine pbc_gram_factors('
            if factors.count(declaration) != 1:
                raise ValueError('Missing scaled Gram factor entry point')
            factors = factors.replace(declaration, 'subroutine pbc_gram_factors_scaled(', 1)
            factors += Path(__file__).with_name('native_gram.f90').read_text()
        text += '\n' + factors
    return text


def patch_source(text, driver='gesvd'):
    if driver not in DRIVERS:
        raise ValueError('Unknown SVD driver: ' + driver)
    old = 'lw=min_MN*min_MN+2*min_MN+max_MN'
    new = 'lw=max(min_MN*min_MN+2*min_MN+max_MN,3*min_MN+max_MN,5*min_MN,1)'
    if text.count(old) != 1:
        raise ValueError('Unexpected TNSP source: expected exactly one SVD workspace expression')
    changes = {'old': old, 'new': new}
    if driver != 'gesvd':
        # DGESDD JOBZ=S requires 4*k*k+7*k real workspace and 8*k integers.
        # TNSP already allocates the latter; complex and single precision stay unchanged.
        new += '\n\t\tif(indata%classType==3) lw=max(lw,4*min_MN*min_MN+7*min_MN)'
        pattern = r"call DGESVD\('S','S',([^\n]+),dWORK,lw,INFO\)"
        def divide_conquer_with_retry(match):
            # DGESDD destroys its input even on positive INFO. Retry the same
            # original matrix using the QR driver when its bidiagonal solve fails.
            return ("call DGESDD('S'," + match[1] + ",dWORK,lw,iw,INFO)\n"
                    "                    if(INFO>0) then\n"
                    "                        call dcopy(length,indata%ddata,1,ddata,1)\n"
                    "                        " + match[0] + "\n"
                    "                    endif")
        text, count = re.subn(pattern, divide_conquer_with_retry, text, flags=re.IGNORECASE)
        if count != 2:
            raise ValueError('Unexpected TNSP source: expected exactly two real8 SVD calls')
        if driver.startswith('gesvdx'):
            text = patch_rectangular_svd(text, square_gram=driver.startswith('gesvdx-gram'),
                                         native_gram=driver.startswith('gesvdx-gram-native'),
                                         read_only_gram=(driver == 'gesvdx-gram-native-view'))
        changes.update(new=new, svd_driver=driver, real8_calls=count)
    return text.replace(old, new), changes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--svd-driver', choices=DRIVERS,
                        default=os.environ.get('TNSP_SVD_DRIVER', 'gesvd'))
    args = parser.parse_args()
    root=Path.cwd().resolve()
    target=root/'build'/'tnsp-compat'
    source=Path.home()/'installGNU/TNSP/TNSP/src/Tensor-3.1/TData.f90'
    installed=Path.home()/'installGNU/libTNSP/libTensor-3.1'
    patched, changes=patch_source(source.read_text(), args.svd_driver)
    original_library=installed/'libTensor-3.1.a'
    provenance={'source':str(source),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
                'patched_source_sha256':hashlib.sha256(patched.encode()).hexdigest(),
                'library':str(original_library),'library_sha256':hashlib.sha256(original_library.read_bytes()).hexdigest(),
                **changes,'compiler':subprocess.check_output(['mpif90','--version'],text=True).splitlines()[0]}
    manifest=target/'patch.json'
    if manifest.is_file() and json.loads(manifest.read_text())==provenance and (target/'libTensor-3.1.a').is_file():
        print(target)
        return
    target.mkdir(parents=True,exist_ok=True)
    for module in installed.glob('*.mod'):
        shutil.copy2(module,target/module.name)
    (target/'TData.f90').write_text(patched)
    subprocess.run(['mpif90','-O2','-fallow-argument-mismatch','-ffree-line-length-none',
                    '-I'+str(installed),'-J.', '-c','TData.f90','-o','TData.o'],cwd=target,check=True,timeout=240)
    shutil.copy2(original_library,target/'libTensor-3.1.a')
    subprocess.run(['ar','rcs','libTensor-3.1.a','TData.o'],cwd=target,check=True)
    manifest.write_text(json.dumps(provenance,indent=2)+'\n')
    print(target)


if __name__ == '__main__':
    main()

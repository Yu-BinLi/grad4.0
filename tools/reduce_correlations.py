"""Site-wise Monte Carlo means first. Chain scatter retains inter-site covariance."""
from pathlib import Path
import argparse,csv,math,json
import numpy as np
def reduce(n,ns,chains,folders,target):
    files={}
    for folder in folders:
        for p in Path(folder).glob('spin_*.bin'):
            idx=int(p.stem[5:])
            if idx in files:raise ValueError('duplicate chain '+str(idx))
            files[idx]=p
    if sorted(files)!=sorted(chains) or len(chains)<2:raise ValueError('incomplete or unexpected chain set')
    shape=(ns,n//2-1,n,n)  # sample,r,j,i; i is the contiguous Fortran axis
    sums=np.zeros(shape[1:],dtype=np.float64)
    estimates=[]
    for idx in sorted(files):
        arr=np.fromfile(str(files[idx]),dtype='<f8').reshape(shape)
        if not np.isfinite(arr).all():raise ValueError('nonfinite')
        if not np.array_equal(arr[:,-1],np.roll(arr[:,-1],n//2,axis=-1)):raise ValueError('nonperiodic antipodal pair')
        sums+=arr.sum(axis=0)
        estimates.append(arr.mean(axis=0).mean(axis=(1,2)))
    mc=sums/(len(chains)*ns)
    mean=mc.mean(axis=(1,2))
    sem=np.std(estimates,axis=0,ddof=1)/math.sqrt(len(chains))
    np.testing.assert_allclose(mean,np.mean(estimates,axis=0),rtol=1e-11,atol=2e-14)
    with (target/'C_site.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['r','i','j','mc_mean_S_dot_S'])
        for (k,j,i),v in np.ndenumerate(mc):w.writerow([k+2,i+1,j+1,'%.17g'%v])
    with (target/'C_x.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['r','mean_S_dot_S','sem_independent_chains','samples','sites'])
        for k,v in enumerate(mean):w.writerow([k+2,'%.17g'%v,'%.17g'%sem[k],len(chains)*ns,n*n])
    np.save(str(target/'chain_means.npy'),np.asarray(estimates))
    (target/'DONE.json').write_text(json.dumps(dict(L=n,rank_first=min(chains),rank_last=max(chains),samples=len(chains)*ns,columns='r=2..L/2',axis='i',normalization='spin-1/2',sites=n*n),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['n','ns','first','count']:p.add_argument(k,type=int)
    p.add_argument('folders',nargs='+')
    a=p.parse_args()
    reduce(a.n,a.ns,range(a.first,a.first+a.count),a.folders,Path.cwd())

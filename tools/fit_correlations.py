"""Fit absolute spin correlations on a log-log scale by resampling whole chains."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import linregress


def fit(r,observed,replicates):
    x=np.log(r);y=np.log(abs(observed));b=np.log(abs(replicates))
    o=linregress(x,y)
    dx=x-x.mean()
    exponent=-(b@dx)/(dx@dx)
    intercept=b.mean(axis=1)+exponent*x.mean()
    amp=np.exp(intercept)
    error=float(exponent.std(ddof=1))
    lo,hi=np.percentile(exponent,[2.5,97.5])
    result=dict(lo=int(r[0]),hi=int(r[-1]),A=float(np.exp(o.intercept)),A_se=float(amp.std(ddof=1)),eta=float(-o.slope),eta_se=error,
        eta_ci025=float(lo),eta_ci975=float(hi),R2_log=float(o.rvalue**2))
    np.testing.assert_allclose(np.polyfit(x,y,1),[o.slope,o.intercept],atol=1e-12,rtol=1e-12)
    return result,exponent,intercept


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('chains', type=Path, help='chain_means.npy from reduce_correlations.py')
    ap.add_argument('--out', type=Path, required=True, help='New output directory')
    ap.add_argument('--rmin', type=int, default=2)
    ap.add_argument('--rmax', type=int)
    ap.add_argument('--counts', type=Path, help='Optional .npy of sample counts for unequal chain lengths')
    ap.add_argument('--seed', type=int, default=122525)
    ap.add_argument('--draws', type=int, default=30000)
    ap.add_argument('--plot', action='store_true')
    args = ap.parse_args()
    curves = np.load(args.chains, allow_pickle=False)
    if curves.ndim != 2 or curves.shape[0] < 2 or not np.isfinite(curves).all():
        ap.error('Expected at least two finite chain means, one column per distance')
    n, cols = curves.shape
    w = np.ones(n) if args.counts is None else np.load(args.counts, allow_pickle=False)
    if (w.shape != (n,) or not np.isfinite(w).all() or np.any(w <= 0)
            or np.any(w != np.floor(w)) or args.draws < 2):
        ap.error('Use positive integer counts and at least two bootstrap draws')
    r = np.arange(2, 2+cols)
    rmax = int(r[-1]) if args.rmax is None else args.rmax
    take = (r >= args.rmin) & (r <= rmax)
    if args.rmin < 2 or rmax > r[-1] or take.sum() < 3:
        ap.error('Select at least three measured distances')
    observed = np.average(curves, weights=w, axis=0)
    rng = np.random.default_rng(args.seed)
    parts = []
    for first in range(0, args.draws, 1024):
        draws = rng.multinomial(n, np.ones(n)/n, size=min(1024, args.draws-first))
        parts.append(((draws*w) @ curves)/(draws @ w)[:, None])
    samples = np.concatenate(parts)
    if np.any(observed[take] == 0) or np.any(samples[:, take] == 0):
        ap.error('Logarithms require nonzero means in the selected interval')
    result, exponent, log_amp = fit(r[take], observed[take], samples[:, take])
    result.update(chains=n, seed=args.seed, bootstrap_draws=args.draws)
    model = result['A']*r**(-result['eta'])
    error = np.abs(samples).std(axis=0, ddof=1)
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out/'fit.json').write_text(json.dumps(result, indent=2)+'\n')
    with (args.out/'correlations.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['r','in_fit','signed_mean','abs_mean','se','model','ratio'])
        writer.writerows(zip(r,take,observed,abs(observed),error,model,abs(observed)/model))
    if args.plot:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
        fig, ax = plt.subplots(figsize=(7.2, 4.8), layout='constrained')
        ax.set(xscale='log', yscale='log', xlabel='Distance r', ylabel=r'$|C_x(r)|$')
        ax.errorbar(r[take], abs(observed[take]), yerr=error[take], fmt='o', capsize=3,
                    mfc='white', mec='#006c73', color='#006c73', label='Monte Carlo')
        if not np.all(take):
            ax.errorbar(r[~take], abs(observed[~take]), yerr=error[~take], fmt='o',
                        capsize=3, color='#708496', label='Excluded')
        x = np.geomspace(args.rmin, rmax, 150)
        lo, hi = np.percentile(np.exp(log_amp[:,None]-exponent[:,None]*np.log(x)), [2.5,97.5], axis=0)
        ax.fill_between(x,lo,hi,color='#fae1d4')
        ax.plot(x, result['A']*x**(-result['eta']), color='#bc4c1c',
                label=r'$\eta=%.3f\pm%.3f$' % (result['eta'],result['eta_se']))
        ax.xaxis.set_major_locator(FixedLocator(r))
        ax.xaxis.set_major_formatter(FixedFormatter([str(k) for k in r]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.legend(frameon=False)
        fig.savefig(args.out/'powerlaw.svg')
        fig.savefig(args.out/'powerlaw.png', dpi=180)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()

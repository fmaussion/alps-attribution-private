"""Why do the natural runs of the smallest and largest 1850 states not converge?

Paired comparison: the same NAT climate j run from state 023 (smallest 1850 volume) and
from state 118 (largest). Per glacier, the mean over the 197 climates of V_118,j - V_023,j
in 1850 / 1900 / 1950 / 2000 / 2005, classified as converged (< 0.005 km3 in 2005),
slow decay, or no decay (2005 difference >= 0.8 x the 1850 one: two stable sizes under
the same climate). Per-glacier table: figs/nat_convergence_per_glacier_state118_vs_023.csv
(made by a scratch extraction, same numbers). Figure: time series of the largest
contributors -> figs/nat_convergence_glaciers.png.
"""
import glob
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R7 = '/home/www/fmaussion/runs/lmr_2025/round7'
OUT = f'{R7}/perm/output/perm_a5v10'
TAB = pd.read_csv(f'{R7}/attribution/figs/nat_convergence_per_glacier_state118_vs_023.csv', index_col=0)
TAB['kind'] = np.where(TAB.d2005 <= 0.005, 'converged',
                       np.where(TAB.d2005 >= 0.8 * TAB.d1850, 'no decay', 'slow decay'))
SHOW = list(TAB[TAB.kind == 'no decay'].d2005.nlargest(5).index) + \
       list(TAB[TAB.kind == 'slow decay'].d2005.nlargest(1).index)


def one(f):
    with xr.open_dataset(f) as ds:
        return ds.volume.sel(rgi_id=SHOW).load().to_pandas() * 1e-9


if __name__ == '__main__':
    runs = {}
    for s in ['023', '118']:
        files = sorted(glob.glob(f'{OUT}/perm_state{s}_nat_ens*_reg11.nc'))
        with ProcessPoolExecutor(16) as ex:
            runs[s] = list(ex.map(one, files))
        runs[s + 'h'] = one(f'{OUT}/perm_state{s}_hist_reg11.nc')
    fig, axs = plt.subplots(2, 3, figsize=(13, 7))
    for ax, rid in zip(axs.flat, SHOW):
        for s, c, ch in [('023', '#85c1e9', '#f1948a'), ('118', '#1b4f72', '#922b21')]:
            m = pd.concat([r[rid] for r in runs[s]], axis=1)
            t = m.index.values
            ax.fill_between(t, m.quantile(0.05, axis=1), m.quantile(0.95, axis=1), color=c,
                            alpha=0.3, lw=0)
            ax.plot(t, m.median(axis=1), color=c, lw=2, label=f'state {s}: natural median, 5–95%')
            ax.plot(runs[s + 'h'].index, runs[s + 'h'][rid], color=ch, lw=1.5,
                    label=f'state {s}: historical')
        r = TAB.loc[rid]
        ax.set_title(f'{rid} ({r.area:.2f} km², {r.kind})\n'
                     f'mean diff 1850 {r.d1850:.3f} -> 2005 {r.d2005:.3f} km³', fontsize=9.5, loc='left')
        ax.set_xlim(1850, 2021)
        ax.grid(alpha=0.3)
        ax.set_ylabel('km³')
    axs.flat[0].legend(fontsize=7.5, frameon=False)
    g = TAB.groupby('kind').agg(n=('d2005', 'size'), area=('area', 'sum'), d1850=('d1850', 'sum'),
                                d2005=('d2005', 'sum'))
    fig.suptitle('Same natural climate, smallest (023) vs largest (118) 1850 state: regional '
                 f'difference 2005 = {TAB.d2005.sum():.1f} km³\n'
                 + ', '.join(f'{k}: {int(v.n)} glaciers, {v.d2005:.1f} km³' for k, v in g.iterrows()),
                 fontsize=10.5, x=0.01, ha='left')
    fig.tight_layout()
    fig.savefig(f'{R7}/attribution/figs/nat_convergence_glaciers.png', dpi=150)
    print(g.round(2))

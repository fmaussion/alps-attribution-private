"""Posterior, fit to the targets, 1850 state and area / length series of a calib_aletsch.py run.

Usage: python analyse.py [tag]
"""
import json
import sys
from itertools import combinations

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

import calib_aletsch as c
import aletsch_forward as af
from oggm.core.adapbs import weighted_quantile

TAG = sys.argv[1] if len(sys.argv) > 1 else 'default'
Q = [0.05, 0.5, 0.95]
BLUE, ORANGE, GREY, RED = '#2a78d6', '#eb6834', '#555555', '#e34948'
SEQ = LinearSegmentedColormap.from_list('blues', ['#cde2fb', '#3987e5', '#104281'])

ds = xr.open_dataset(c.OUT / f'{af.RGI_ID}_{TAG}.nc')
static = json.loads(ds.attrs['static'])
w = ds.weight.values

# Glacier name (RGI6 attributes, via OGGM) and the round5 dynamic melt_f
# (from the round5 calibration CSV on the cluster web server)
R5_CSV = ('https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/round5/output/'
          f'{af.EXP}_ys1500/dyn_calib_reg11.csv')
try:   # only the v7 trees have a round5 calibration
    R5_MELT_F = float(pd.read_csv(R5_CSV, index_col=0).loc[af.RGI_ID, 'melt_f_dynamic_calibration'])
except Exception:
    R5_MELT_F = np.nan

# The static and the round5 (dyn melt_f) runs, for comparison
c._init_worker()
NAME = str(c._gdir.name).strip() or af.RGI_ID
gdir = c._gdir
t = af.targets(gdir)
refs = {}
for name, th in [('static', [static[p] for p in c.PARAMS]),
                 ('round5 dyn melt_f', [R5_MELT_F, static['prcp_fac'], static['temp_bias']])]:
    refs[name] = (th, c.run_particle((f'_ref_{name[:3]}', th, gdir.rgi_area_m2, t['state_year'])))


def wq(x, q=Q):
    return weighted_quantile(np.asarray(x), w, q)


def fq(v, fmt='.2f'):
    return f'{v[1]:{fmt}} [{v[0]:{fmt}}, {v[2]:{fmt}}]'


print(f"{af.RGI_ID} {TAG}: {len(w)} runs, {int(ds.iteration.max())} iterations, "
      f"{int((ds.error != '').sum())} failed, final Neff {float(ds.adapbs_neff[-1]):.0f}")
print(ds[[v for v in ds.data_vars if v.startswith('adapbs_')]].to_dataframe().round(3).to_string())

rows = []
for k, p in enumerate(c.PARAMS):
    rows.append(dict(quantity=p, prior=f"{ds.attrs['prior_centre'][k]:.2f} in "
                     f"[{ds.attrs['prior_min'][k]:.2f}, {ds.attrs['prior_max'][k]:.2f}]",
                     posterior=fq(wq(ds[p])), mean=f'{np.average(ds[p], weights=w):.2f}'))
print('\nPosterior median [5-95%]:')
print(pd.DataFrame(rows).set_index('quantity').to_string())

fmts = {'dmdtda': '.0f', 'area_km2': '.1f', 'vol_km3': '.2f'}
rows = []
for k, tg in enumerate(ds.target.values):
    ok = np.isfinite(ds.pred[:, k])
    row = dict(target=tg, obs=f'{float(ds.obs[k]):{fmts[tg]}} +- {float(ds.obs_err[k]):{fmts[tg]}}',
               posterior=fq(weighted_quantile(ds.pred[ok, k].values, w[ok], Q), fmts[tg]))
    for name, (_, r) in refs.items():
        row[name] = f'{r["pred"][k]:{fmts[tg]}}'
    rows.append(row)
ok = np.isfinite(ds.dmdtda_model_area)
rows.append(dict(target='dmdtda per model area',
                 posterior=fq(weighted_quantile(ds.dmdtda_model_area[ok].values, w[ok], Q), '.0f'),
                 **{n: f'{r["dmdtda_model_area"]:.0f}' for n, (_, r) in refs.items()}))
i50 = 1850 - af.YS
for v, unit, f in [('area_km2', 'km2', '.1f'), ('volume_km3', 'km3', '.2f')]:
    x = ds[v].sel(time=1850).values
    ok = np.isfinite(x)
    rows.append(dict(target=f'{v[:-4]} 1850 ({unit})',
                     posterior=fq(weighted_quantile(x[ok], w[ok], Q), f),
                     **{n: f'{r[v.split("_")[0] if v != "volume_km3" else "volume"][i50]:{f}}'
                        for n, (_, r) in refs.items()}))
print('\nTargets and 1850 state, posterior median [5-95%]:')
print(pd.DataFrame(rows).set_index('target').fillna('').to_string())

# Pairwise posterior
fig, axs = plt.subplots(1, 3, figsize=(14, 4), layout='constrained')
for ax, (i, j) in zip(axs, combinations(range(3), 2)):
    pi, pj = c.PARAMS[i], c.PARAMS[j]
    h, xe, ye = np.histogram2d(ds[pi], ds[pj], bins=30, weights=w,
                               range=[[ds.attrs['prior_min'][i], ds.attrs['prior_max'][i]],
                                      [ds.attrs['prior_min'][j], ds.attrs['prior_max'][j]]])
    m = ax.pcolormesh(xe, ye, np.ma.masked_equal(h, 0).T, cmap=SEQ)
    for (name, (th, _)), mk in zip(refs.items(), ['x', '+']):
        ax.plot(th[i], th[j], mk, color=RED, ms=11, mew=2, label=name)
    ax.set_xlabel(pi)
    ax.set_ylabel(pj)
fig.colorbar(m, ax=axs, label='posterior weight', shrink=0.8)
axs[0].legend(fontsize=8, frameon=False)
fig.suptitle(f'{af.RGI_ID} {NAME}: AdaPBS posterior ({TAG})')
fig.savefig(c.OUT / f'{af.RGI_ID}_{TAG}_pairwise.png', dpi=150)

# Area and length 1850-2025
time = ds.time.values
sel = time >= 1850
fig, axs = plt.subplots(1, 2, figsize=(13, 4.5), layout='constrained')
try:
    lec = gdir.get_ref_length_data()
except Exception as e:
    lec = None
    print('no Leclercq data:', e)
for ax, v, lab in [(axs[0], 'area_km2', 'area (km²)'), (axs[1], 'length_m', 'length change (km)')]:
    x = ds[v].values[:, sel]
    if v == 'length_m':
        # Length change relative to the RGI-date state (model and Leclercq
        # lengths are not defined the same way)
        iref = list(time[sel]).index(t['state_year'])
        x = (x - x[:, [iref]]) * 1e-3
    qs = np.array([weighted_quantile(np.where(np.isfinite(x[:, i]), x[:, i], np.nan), w, Q)
                   for i in range(x.shape[1])])
    ax.fill_between(time[sel], qs[:, 0], qs[:, 2], color=BLUE, alpha=0.25, lw=0,
                    label='AdaPBS posterior 5-95%')
    ax.plot(time[sel], qs[:, 1], color=BLUE, lw=2, label='AdaPBS posterior median')
    for (name, (_, r)), col, ls in zip(refs.items(), [GREY, ORANGE], ['--', '-']):
        y = r['area'][sel] if v == 'area_km2' else (r['length'][sel] - r['length'][sel][iref]) * 1e-3
        ax.plot(time[sel], y, color=col, ls=ls, lw=1.5, label=name)
    if v == 'area_km2':
        ax.errorbar([t['state_year']], [t['area_km2']], yerr=[float(ds.obs_err[1])], fmt='o',
                    color='black', ms=6, capsize=3, label='RGI area ±1σ')
    elif lec is not None:
        lc = lec['length'] if 'length' in lec else lec.iloc[:, 0]
        lc = lc.dropna()
        lc = lc.loc[lc.index >= 1850]
        yr = lc.index[np.argmin(np.abs(lc.index - t['state_year']))]
        ax.plot(lc.index, (lc - lc.loc[yr]) * 1e-3, '.', color='black', ms=4,
                label=f'Leclercq (relative to {yr})')
    ax.set_ylabel(lab)
    ax.set_xlabel('year')
    ax.spines[['top', 'right']].set_visible(False)
axs[0].legend(fontsize=8, frameon=False)
axs[1].legend(fontsize=8, frameon=False)
fig.suptitle(f'{af.RGI_ID} {NAME}, 1850-2025 ({TAG})')
fig.savefig(c.OUT / f'{af.RGI_ID}_{TAG}_series.png', dpi=150)
print('figures in', c.OUT)

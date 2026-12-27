"""NAT ensemble spread over the Alps (glacier-area weighted), and shifted NAT counterfactuals.

The Alps-wide version of nat_spread_for_mira/nat_spread_hef.py: JJAS temperature of the
197 newnat NAT members, weighted by the RGI area of the glaciers of the round 7 subset
(ens_v8_adapbs_a5v10) per LMR grid cell, plus the shared HIST series (strand ens010,
lmr_seas_fullsplit_oldBE_BE_on_all; identical for all strands from 1850).

Figures (figs/):
- nat_spread_alps.png: (a) 31-yr centred running mean, NAT min-max / 5-95% / median and
  HIST; (b) the across-member std of the 31-yr mean.
- nat_shift_alps.png (1000-2005) and nat_shift_alps_1750.png (zoom): the same NAT ensemble shifted cooler by DELTAS (default 0.2 and
  0.5 K) from 1850, linear ramp 1850 -> 1900 (as data/build_nat_shift.py, which wrote
  the forcing of the round7 perm_a5v10_shift-* runs), against the original.
  The shift is uniform in space, so the weighted series is just NAT - delta * ramp.

Cache: series/nat_jjas_glacw_newnat_r7.csv (delete to recompute, ~1 min).
    python nat_spread_alps.py
"""
import glob
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
UNST = f'{ROOT}/data/unstacked'
NAT_DIR = f'{UNST}/lmr_seas_fullsplit_oldBE_newnat/ensemble'
HIST_F = f'{UNST}/lmr_seas_fullsplit_oldBE_BE_on_all/ensemble/tp_monthly_ens010.nc'
STATS = f'{ROOT}/round7/filtered_ens/ens_v8_adapbs_a5v10/glacier_statistics_reg11.csv'
CACHE = f'{HERE}/series/nat_jjas_glacw_newnat_r7.csv'
DELTAS = [float(d) for d in os.environ.get('DELTAS', '0.2 0.5').split()]
RAMP = (1850, 1900)
WIN = 31
NAT_C, HIST_C, SHIFT_C, INK2 = '#2e86c1', '#c0392b', '#7d3c98', '#52514e'
CODER = xr.coders.CFDatetimeCoder(use_cftime=True)


def weights(f):
    st = pd.read_csv(STATS, index_col=0)
    with xr.open_dataset(f, decode_times=CODER) as ds:
        lat, lon = ds.lat.values, ds.lon.values
    w = np.zeros((len(lat), len(lon)))
    ilat = np.abs(st.cenlat.values[:, None] - lat).argmin(axis=1)
    ilon = np.abs(st.cenlon.values[:, None] - lon).argmin(axis=1)
    np.add.at(w, (ilat, ilon), st.rgi_area_km2.values)
    return xr.DataArray(w / w.sum(), coords={'lat': lat, 'lon': lon}, dims=('lat', 'lon'))


def jjas(args):
    f, w = args
    with xr.open_dataset(f, decode_times=CODER) as ds:
        t = ds.tas.where(ds.time.dt.month.isin([6, 7, 8, 9]), drop=True)
        t = t.groupby('time.year').mean()
        return ((t * w).sum(['lat', 'lon']) - 273.15).to_series()


if not os.path.exists(CACHE):
    files = sorted(glob.glob(f'{NAT_DIR}/tp_nat_monthly_ens*.nc'))
    w = weights(files[0])
    with ProcessPoolExecutor(8) as ex:
        s = list(ex.map(jjas, [(f, w) for f in files + [HIST_F]]))
    names = [os.path.basename(f)[-9:-3] for f in files] + ['hist']
    pd.DataFrame(dict(zip(names, s))).to_csv(CACHE)
T = pd.read_csv(CACHE, index_col=0)
T.index = T.index.astype(int)
hist = T.pop('hist')
nat = T
yrs = nat.index.values
ramp = pd.Series(np.clip((yrs - RAMP[0]) / (RAMP[1] - RAMP[0]), 0, 1), index=nat.index)


def roll(df):
    return df.rolling(WIN, center=True, min_periods=WIN).mean()


def band(df, nmin=100):
    ok = df.notnull().sum(axis=1) >= nmin
    q = df.quantile([0, 0.05, 0.5, 0.95, 1], axis=1).T.where(ok, np.nan)
    q.columns = ['min', 'p5', 'p50', 'p95', 'max']
    return q


def style(ax):
    ax.grid(alpha=0.3)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    for y in RAMP:
        ax.axvline(y, color='0.4', ls=':', lw=1)


n31, h31 = roll(nat), roll(hist)
q = band(n31)
X1 = int(q.p50.last_valid_index())

# --- figure 1: the spread -------------------------------------------------------------
fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
a1.fill_between(q.index, q['min'], q['max'], color=NAT_C, alpha=0.2, lw=0, label='NAT min–max')
a1.fill_between(q.index, q.p5, q.p95, color=NAT_C, alpha=0.4, lw=0, label='NAT 5–95%')
a1.plot(q.index, q.p50, color=NAT_C, lw=1.5, label='NAT median')
a1.plot(h31.index, h31.where(h31.index >= RAMP[0]), color=HIST_C, lw=1.8,
        label='HIST (shared from 1850)')
a1.set_ylabel('°C')
a1.set_title(f'(a) JJAS temperature over the Alps, glacier-area weighted, {WIN}-yr running '
             f'mean, {nat.shape[1]} NAT members', loc='left', fontsize=10.5)
a1.legend(loc='upper right', fontsize=8.5, frameon=False, ncol=2)
sd = n31.std(axis=1).where(n31.notnull().sum(axis=1) >= 100)
a2.plot(sd.index, sd, color='k', lw=1.5)
a2.set_ylim(bottom=0)
a2.set_ylabel('K')
a2.set_xlabel(f'Year (centre of the {WIN}-yr window)')
a2.set_title(f'(b) Standard deviation across NAT members of the {WIN}-yr running mean',
             loc='left', fontsize=10.5)
for ax in (a1, a2):
    style(ax)
a2.set_xlim(1000, X1)
fig.savefig(f'{HERE}/figs/nat_spread_alps.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# --- figure 2: shifted NAT (full period and zoom) ----------------------------------------
h31x = h31.where(h31.index >= RAMP[0])   # HIST is member-specific before 1850
for X0, sfx, fs in [(1000, '', 9.5), (1750, '_1750', 10)]:
    fig, axs = plt.subplots(len(DELTAS), 1, figsize=(11, 3.6 * len(DELTAS)), sharex=True,
                            sharey=True)
    axs = np.atleast_1d(axs)
    rows = []
    for ax, d in zip(axs, DELTAS):
        qs = band(roll(nat.sub(d * ramp, axis=0)))
        ax.fill_between(q.index, q.p5, q.p95, color=NAT_C, alpha=0.35, lw=0, label='NAT 5–95%')
        ax.plot(q.index, q.p50, color=NAT_C, lw=1.5, label='NAT median')
        ax.fill_between(qs.index, qs.p5, qs.p95, color=SHIFT_C, alpha=0.18, lw=0,
                        label=f'NAT − {d:g} K, 5–95%')
        ax.plot(qs.index, qs.p50, color=SHIFT_C, lw=1.5, ls='--',
                label=f'NAT − {d:g} K, median')
        ax.plot(h31x.index, h31x, color=HIST_C, lw=1.8, label='HIST')
        style(ax)
        ax.set_ylabel('°C')
        w = (q.p95 - q.p5).loc[1950:1990].mean()
        sdv = sd.loc[1950:1990].mean()
        ax.set_title(f'({"abc"[len(rows)]}) NAT {d:g} K cooler from 1850 (linear ramp '
                     f'{RAMP[0]}–{RAMP[1]}) = {d / sdv:.1f}× the across-member std of the '
                     f'{WIN}-yr mean after 1950 ({sdv:.2f} K)', loc='left', fontsize=fs)
        rows.append({'delta_K': d, 'nat_std_31yr_1950-1990': sdv,
                     'nat_p5_p95_width_1950-1990': w})
        if len(rows) == 1:
            ax.legend(loc='upper left', fontsize=8.5, frameon=False, ncol=3)
    axs[-1].set_xlim(X0, X1)
    axs[-1].set_xlabel(f'Year (centre of the {WIN}-yr window)')
    fig.suptitle('JJAS temperature over the Alps, glacier-area weighted, 31-yr running mean: '
                 'original and shifted natural counterfactuals', x=0.01, ha='left', fontsize=11.5)
    fig.tight_layout()
    fig.savefig(f'{HERE}/figs/nat_shift_alps{sfx}.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
print(pd.DataFrame(rows).round(3).to_string(index=False))
print('31-yr mean, NAT median / HIST:')
print(pd.DataFrame({'nat_p50': q.p50, 'nat_p5': q.p5, 'nat_p95': q.p95, 'hist': h31})
      .loc[[1700, 1835, 1875, 1900, 1950, 1975, 1990]].round(2))

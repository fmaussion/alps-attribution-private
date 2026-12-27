"""Round 8 forcing over the Alps: 31-yr running mean of the glacier-area weighted JJAS
temperature, NAT (blue) and HIST (red) trajectories, for every offset scale, and the
across-member std of the 31-yr mean over time (round 8 version of
climate_analysis/nat_spread_alps.py, same weights: RGI area of the round 7 subset per LMR cell).

Trajectories (round 8 members are not paired with the NAT members):
- NAT member i = LMR member i (1-1849) + Mira's NAT member k(i) (1850-), k(i) the i-th of her
  197 members (`members_nat.txt`), cycling for i > 197. Any pairing is a random one: the
  LMR and NAT members are independent.
- HIST member i = LMR member i + the single HIST series (1850-).
- Reference: Mira's 197 newnat NAT members as delivered (her pre-1850 member + her NAT).

Cache: series/lmr_jjas_glacw_mc<s>.csv (LMR members, °C); the NAT / HIST series come from
climate_analysis/series/nat_jjas_glacw_newnat_r7.csv.
    python plot_forcing_spread.py -> figs/forcing_spread_alps.png, forcing_spread_alps_1700.png
"""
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
ENS = f'{ROOT}/data/unstacked/lmr_ens_v20261105'
STATS = f'{ROOT}/round7/filtered_ens/ens_v8_adapbs_a5v10/glacier_statistics_reg11.csv'
NAT_CACHE = f'{ROOT}/climate_analysis/series/nat_jjas_glacw_newnat_r7.csv'
NAT_MEMBERS = f'{ROOT}/data/unstacked/lmr_BE_on_all_laprec_v20261031/members_nat.txt'
SCALES = ['0.0', '1.0', '1.5']
N = 200
SPLIT = 1850
WIN = 31
NMIN = 100
NAT_C, HIST_C, INK2 = '#2e86c1', '#c0392b', '#52514e'
SCALE_C = dict(zip(SCALES, ['#9ecae1', '#3182bd', '#08306b']))
CODER = xr.coders.CFDatetimeCoder(use_cftime=True)
os.makedirs(f'{HERE}/series', exist_ok=True)
os.makedirs(f'{HERE}/figs', exist_ok=True)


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


def lmr(s):
    cache = f'{HERE}/series/lmr_jjas_glacw_mc{s}.csv'
    if not os.path.exists(cache):
        files = [f'{ENS}/lmr_mc{s}/ensemble/tp_monthly_ens{i:03d}.nc' for i in range(1, N + 1)]
        w = weights(files[0])
        with ProcessPoolExecutor(8) as ex:
            out = list(ex.map(jjas, [(f, w) for f in files]))
        pd.DataFrame({f'ens{i:03d}': x for i, x in zip(range(1, N + 1), out)}).to_csv(cache)
    df = pd.read_csv(cache, index_col=0)
    df.index = df.index.astype(int)
    return df


T = pd.read_csv(NAT_CACHE, index_col=0)
T.index = T.index.astype(int)
hist = T.pop('hist')
mira = T                                            # her 197 NAT members, 1-2020
nat_ids = [f'ens{int(x):03d}' for x in open(NAT_MEMBERS).read().split()]
assert len(nat_ids) == 197 and set(nat_ids) <= set(mira.columns)
yrs = mira.index


def trajectories(s):
    L = lmr(s).reindex(yrs)
    nat, hst = {}, {}
    for j, c in enumerate(L.columns):
        pre = L[c].where(yrs < SPLIT)
        nat[c] = pre.fillna(mira[nat_ids[j % len(nat_ids)]].where(yrs >= SPLIT))
        hst[c] = pre.fillna(hist.where(yrs >= SPLIT))
    return pd.DataFrame(nat), pd.DataFrame(hst)


def roll(df):
    return df.rolling(WIN, center=True, min_periods=WIN).mean()


def band(df):
    ok = df.notnull().sum(axis=1) >= NMIN
    q = df.quantile([0, 0.05, 0.5, 0.95, 1], axis=1).T.where(ok, np.nan)
    q.columns = ['min', 'p5', 'p50', 'p95', 'max']
    return q


def sd(df):
    return df.std(axis=1).where(df.notnull().sum(axis=1) >= NMIN)


def style(ax):
    ax.grid(alpha=0.3)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    for y in (1850, 1900):
        ax.axvline(y, color='0.4', ls=':', lw=1)


R = {s: tuple(roll(x) for x in trajectories(s)) for s in SCALES}
m31 = roll(mira)
X1 = int(band(m31).p50.last_valid_index())

rows = {}
for s, (n31, h31) in R.items():
    sn = sd(n31)
    rows[f'mc{s}'] = {'1700-1834': sn.loc[1700:1834].mean(), 'min 1835-1900': sn.loc[1835:1900].min(),
                      'year of min': int(sn.loc[1835:1900].idxmin()),
                      '1920-1990': sn.loc[1920:1990].mean()}
sm = sd(m31)
rows['Mira (newnat)'] = {'1700-1834': sm.loc[1700:1834].mean(), 'min 1835-1900': sm.loc[1835:1900].min(),
                         'year of min': int(sm.loc[1835:1900].idxmin()),
                         '1920-1990': sm.loc[1920:1990].mean()}
tab = pd.DataFrame(rows).T
tab.round(3).to_csv(f'{HERE}/figs/forcing_spread_alps_std31.csv')
print('Across-member std of the 31-yr running mean (K), NAT trajectories:')
print(tab.round(3).to_string())


def figure(x0, sfx):
    fig, axs = plt.subplots(len(SCALES) + 1, 1, figsize=(11, 11.5), sharex=True,
                            gridspec_kw={'height_ratios': [1] * len(SCALES) + [1.2]})
    sel = slice(x0 - WIN, X1 + WIN)
    for k, (ax, s) in enumerate(zip(axs, SCALES)):
        n31, h31 = R[s]
        q, qh = band(n31.loc[sel]), band(h31.loc[sel])
        ax.fill_between(q.index, q['min'], q['max'], color=NAT_C, alpha=0.2, lw=0,
                        label='NAT min–max')
        ax.fill_between(q.index, q.p5, q.p95, color=NAT_C, alpha=0.4, lw=0, label='NAT 5–95%')
        ax.plot(q.index, q.p50, color=NAT_C, lw=1.5, label='NAT median')
        ah = qh[qh.index >= SPLIT - WIN // 2]
        ax.fill_between(ah.index, ah.p5, ah.p95, color=HIST_C, alpha=0.25, lw=0,
                        label='HIST 5–95%')
        ax.plot(ah.index, ah.p50, color=HIST_C, lw=1.8, label='HIST median')
        ax.set_ylabel('°C')
        ax.set_title(f'({"abc"[k]}) lmr_mc{s}: JJAS temperature, glacier-area weighted, {WIN}-yr '
                     f'running mean ({N} LMR members, NAT = LMR + Mira\'s NAT from 1850)',
                     loc='left', fontsize=10)
        if k == 0:
            ax.legend(loc='upper left', fontsize=8, frameon=False, ncol=3)
        style(ax)
    lo = min(R[s][0].loc[x0:X1].min().min() for s in SCALES)
    hi = max(R[s][0].loc[x0:X1].max().max() for s in SCALES)
    hi = max(hi, max(R[s][1].loc[x0:X1].max().max() for s in SCALES))
    for ax in axs[:-1]:
        ax.set_ylim(lo - 0.05, hi + 0.05 + (0.25 if x0 > 1500 else 0.1) * (hi - lo))
    ax = axs[-1]
    ax.plot(sm.index, sm, color='0.55', lw=1.6, label="Mira's 197 newnat NAT (round 7)")
    for s in SCALES:
        n31, h31 = R[s]
        ax.plot(n31.index, sd(n31), color=SCALE_C[s], lw=1.6, label=f'NAT, mc{s}')
    for s in SCALES:
        h = sd(R[s][1])
        ax.plot(h.index, h.where(h.index >= SPLIT - WIN // 2), color=SCALE_C[s], lw=1.1,
                ls=(0, (3, 2)), label=f'HIST, mc{s}' if s == SCALES[-1] else '_nolegend_')
    ax.plot([], [], color=INK2, lw=1.1, ls=(0, (3, 2)), label='HIST (dashed, per scale)')
    ax.set_ylim(bottom=0)
    ax.set_ylabel('K')
    ax.set_xlabel(f'Year (centre of the {WIN}-yr window)')
    ax.set_title(f'({"abcd"[len(SCALES)]}) Standard deviation across members of the {WIN}-yr '
                 'running mean', loc='left', fontsize=10)
    h, l = ax.get_legend_handles_labels()
    keep = [i for i, x in enumerate(l) if not x.startswith('HIST, ')]
    ax.legend([h[i] for i in keep], [l[i] for i in keep], loc='upper left', fontsize=8,
              frameon=False, ncol=2)
    style(ax)
    ax.set_xlim(x0, X1)
    fig.tight_layout()
    f = f'{HERE}/figs/forcing_spread_alps{sfx}.png'
    fig.savefig(f, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print('->', f)


figure(1000, '')
figure(1700, '_1700')

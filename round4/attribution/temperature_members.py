# Temperature-only detection for all five HIST strands, against the NAT
# ensemble (new NAT forcing by default).
#
# 1. figs/nat_anomaly_members_<EXP>.png: as nat_anomaly_<EXP>.png
#    (nat_spread.py, figure 2), with the 5 HIST strands. 30-yr mean JJAS
#    temperature (glacier-weighted), anomaly from each run's 1800-1850 mean.
# 2. figs/attr_temperature_members_<EXP>_w<W>.png + .csv: SNR (15-yr mean
#    ending at t minus 1820-1850, as attribution.py) of
#    - the glacier-weighted JJAS temperature,
#    - a "toy glacier" (first-order linear response, tau = 20 / 50 yr),
#    - OGGM regional volume,
#    per HIST strand, and the first year after which SNR stays > 2.
#
# The HIST temperatures (jjas_hists_v20261005 strands) are cached in
# figs/hist_jjas_temp_glacw_<EXP>.csv; the NAT ones come from the nat_spread.py
# cache (run that first). Run from round4/attribution/ with the oggm_env
# python. Env vars: EXP, WINDOW.
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt

EXP = os.environ.get('EXP', 'lam8_jjas_dyn_newnat')
WINDOW = int(os.environ.get('WINDOW', 15))
HIST_DIR = os.environ.get('HIST_DIR', 'jjas_hists_v20261005')
FORCING = '/home/www/fmaussion/runs/lmr_2025/data/unstacked/lmr_seas_fullsplit_oldBE'
FILTERED = f'../ensemble/filtered/{EXP}'
MEMBERS = ['ens124', 'ens053', 'ens183', 'ens153', 'ens178']
COLORS = ['#f1948a', '#e74c3c', '#c0392b', '#922b21', '#4a0f0a']
NAT_C, NAT_DARK = '#2e86c1', '#1b4f72'
BASELINE = (1820, 1850)
ANOM_BASE = (1800, 1850)
T_END = 2021
TAUS = [20, 50]
X0 = 1000


def glacier_weights(f):
    """RGI area of the common-subset glaciers per grid cell (as nat_spread.py)."""
    st = pd.read_csv(f'{FILTERED}/glacier_statistics_reg11.csv', index_col=0)
    with xr.open_dataset(f, use_cftime=True) as ds:
        lat, lon = ds.lat.values, ds.lon.values
    w = xr.DataArray(np.zeros((len(lat), len(lon))), coords={'lat': lat, 'lon': lon},
                     dims=('lat', 'lon'))
    ilat = np.abs(st.cenlat.values[:, None] - lat).argmin(axis=1)
    ilon = np.abs(st.cenlon.values[:, None] - lon).argmin(axis=1)
    np.add.at(w.values, (ilat, ilon), st.rgi_area_km2.values)
    return w / w.sum()


def jjas(f, w):
    with xr.open_dataset(f, use_cftime=True) as ds:
        t = ds.tas.where(ds.time.dt.month.isin([6, 7, 8, 9]), drop=True)
        t = t.groupby('time.year').mean()
        return ((t * w).sum(['lat', 'lon']) - 273.15).to_series()


nat_t = pd.read_csv(f'figs/nat_jjas_temp_glacw_{EXP}.csv', index_col=0).drop(columns='hist_ens183')
cache = f'figs/hist_jjas_temp_glacw_{EXP}.csv'
if not os.path.exists(cache):
    files = [f'{FORCING}/{HIST_DIR}/ensemble/tp_monthly_{m}.nc' for m in MEMBERS]
    w = glacier_weights(files[0])
    with ProcessPoolExecutor(5) as ex:
        series = list(ex.map(jjas, files, [w] * len(files)))
    pd.DataFrame(dict(zip(MEMBERS, series))).to_csv(cache)
hist_t = pd.read_csv(cache, index_col=0)
# Sanity check: HIST == NAT of the same member before 1850 (same forcing)
pre = (hist_t.loc[:1849] - nat_t[MEMBERS].loc[:1849]).abs().max().max()
print(f'max |HIST - NAT| before 1850: {pre:.2e} K')

# %% 1. 30-yr mean anomaly from 1800-1850, all strands
def anom30(df):
    return df.rolling(30, min_periods=30).mean() - df.loc[ANOM_BASE[0]:ANOM_BASE[1]].mean()


na, ha = anom30(nat_t), anom30(hist_t)
q = na.quantile([0.05, 0.5, 0.95], axis=1).T.where(nat_t.notnull().sum(axis=1) >= 100)
fig, ax = plt.subplots(figsize=(11, 4.2))
ax.fill_between(q.index, q[0.05], q[0.95], color=NAT_C, alpha=0.2, lw=0,
                label='NAT members, 5–95%')
ax.plot(q.index, q[0.5], color=NAT_DARK, lw=2, label='NAT median')
for m, c in zip(MEMBERS, COLORS):
    ax.plot(ha.index, ha[m], color=c, lw=1.6, label=f'HIST {m}')
ax.axhline(0, color='0.4', lw=0.8)
for y in (1850, 1900):
    ax.axvline(y, color='0.4', lw=1, ls=':')
ax.set_xlim(X0, ha.index.max())
ax.set_ylabel('K')
ax.set_xlabel('Year (end of the 30-yr window)')
ax.set_title(f'JJAS temperature (glacier-weighted): 30-yr mean, anomaly from each '
             f'run\'s {ANOM_BASE[0]}–{ANOM_BASE[1]} mean ({EXP})', fontsize=11, loc='left')
ax.legend(loc='upper left', fontsize=9, frameon=False, ncol=2)
ax.grid(alpha=0.3)
fig.savefig(f'figs/nat_anomaly_members_{EXP}.png', dpi=150, bbox_inches='tight')
plt.close(fig)
print('30-yr anomaly vs 1800-1850 (K):')
print(pd.concat([ha.loc[[1900, 1950, 2000, T_END]],
                 q[0.5].loc[[1900, 1950, 2000, T_END]].rename('NAT med')], axis=1).round(2).to_string())

# %% 2. SNR: temperature, toy glacier, OGGM volume
def delta(df):
    return (df.rolling(WINDOW, min_periods=WINDOW).mean()
            - df.loc[BASELINE[0]:BASELINE[1]].mean())


def linear_response(df, tau):
    """First-order response to the full series from year 1 (as attribution_temperature.py)."""
    x = df.values.astype(float)
    out = np.full_like(x, np.nan)
    f = np.nanmean(x[:100], axis=0)
    for i in range(len(x)):
        ok = np.isfinite(x[i])
        f = np.where(ok, f + (x[i] - f) / tau, np.nan)
        out[i] = f
    return pd.DataFrame(out, index=df.index, columns=df.columns)


def emergence(s, th):
    """First year after which s stays above th until the end (NaN if not at the end)."""
    if not s.iloc[-1] > th:
        return np.nan
    below = s.index[~(s > th).values]
    return s.index[0] if len(below) == 0 else below[-1] + 1


# OGGM volume in year t is the state at the start of t (climate up to t-1):
# shift the temperature by one year, as attribution_temperature.py
tn, th_ = nat_t.copy(), hist_t.copy()
tn.index = tn.index.astype(int) + 1
th_.index = th_.index.astype(int) + 1
both = pd.concat([tn, th_.add_prefix('hist_')], axis=1)
QUANT = {'JJAS temperature': (tn, th_, +1)}
for tau in TAUS:
    lr = linear_response(both, tau)
    QUANT[f'toy glacier τ={tau}'] = (lr[tn.columns], lr[th_.add_prefix('hist_').columns]
                                     .rename(columns=lambda c: c[5:]), +1)
vol_n = pd.read_csv(f'{FILTERED}/volume_km3_nat_ens_reg11.csv', index_col=0)
vol_h = pd.read_csv(f'{FILTERED}/volume_km3_hist_ens_reg11.csv', index_col=0)[MEMBERS]
vol_n.index, vol_h.index = vol_n.index.astype(int), vol_h.index.astype(int)
QUANT['OGGM volume'] = (vol_n, vol_h, -1)

yrs = np.arange(BASELINE[1] + 1, T_END + 1)
snr, rows = {}, []
for name, (n, h, sign) in QUANT.items():
    dn, dh = delta(n).loc[yrs], delta(h).loc[yrs]
    s = sign * dh.sub(dn.median(axis=1), axis=0).div(dn.std(axis=1), axis=0)
    snr[name] = s
    for m in MEMBERS:
        rows.append(dict(quantity=name, member=m, snr_1950=s.loc[1950, m],
                         snr_1975=s.loc[1975, m], snr_2000=s.loc[2000, m],
                         snr_2021=s.loc[T_END, m], toe_snr1=emergence(s[m], 1),
                         toe_snr2=emergence(s[m], 2)))
tab = pd.DataFrame(rows)
tab.to_csv(f'figs/attr_temperature_members_{EXP}_w{WINDOW}.csv', index=False)
with pd.option_context('display.width', 200):
    print(tab.round(2).to_string(index=False))

# One panel per quantity, the 5 strands in each
fig, axes = plt.subplots(len(QUANT), 1, figsize=(10, 2.6 * len(QUANT)), sharex=True,
                         sharey=True, gridspec_kw=dict(hspace=0.12))
for ax, (name, s) in zip(axes, snr.items()):
    for m, c in zip(MEMBERS, COLORS):
        ax.plot(yrs, s[m], color=c, lw=1.8, label=f'HIST {m}')
    for thr, c in zip([1, 1.6, 2], ['#f5b041', '#e67e22', '#c0392b']):
        ax.axhline(thr, color=c, ls='--', lw=1)
    ax.axhline(0, color='0.4', lw=0.8)
    ax.axvline(1900, color='0.4', lw=1, ls=':')
    ax.set_title(name, fontsize=11, loc='left', fontweight='bold')
    ax.set_ylabel('SNR')
    ax.grid(alpha=0.3)
axes[0].legend(loc='upper left', fontsize=8.5, frameon=False, ncol=5)
axes[-1].set_xlim(yrs[0], yrs[-1])
axes[-1].set_xlabel('Year t (end of the window)')
fig.suptitle(f'Detection SNR: temperature vs glacier ({EXP}, {WINDOW}-yr mean ending at t, '
             f'minus {BASELINE[0]}–{BASELINE[1]})', y=0.935)
fig.savefig(f'figs/attr_temperature_members_{EXP}_w{WINDOW}.png', dpi=150, bbox_inches='tight')

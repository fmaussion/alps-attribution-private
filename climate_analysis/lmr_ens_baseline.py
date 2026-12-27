"""Is the central value of Mira's pre-1850 ensemble the LMR Seasonal anomaly?

Each NAT member before 1850 = obs 1961-1990 climatology + (low-passed LMR
anomaly + white noise). With 197 members the noise averages out, so the
ensemble mean minus the climatology should be the (low-passed) LMR anomaly.

- Climatology: 1961-1990 monthly mean of the HIST forcing
  (BE_on_all strand 010, == BE from 1900), per 1° cell.
- Ensemble: the 197 newnat NAT members (== BE_on_all HIST strands < 1850).
- LMR Seasonal (Meng et al. 2025, 2°, DJF/MAM/JJA/SON, stamped on the
  middle month; DJF of year Y = Dec Y-1 + Jan/Feb Y), bilinearly
  interpolated to the 1° cells, with two references: as delivered, and
  re-referenced to its own 1961-1990 mean.
- Everything glacier-area weighted over the 1° cells (round5 common
  subset), and 31-yr centred running means for the comparison.

Second check: is the shared HIST series (BE_on_all, all strands identical
from 1850) a linear 1850->1900 blend of the central LMR JJA into BE?
Decadal means of HIST, BE (series/tas_jjas_anom_1961-1990.csv), central
LMR JJA and the blend.

Outputs: figs/lmr_ens_baseline.png, series/lmr_ens_baseline_seasonal.csv,
series/lmr_ens_baseline_blend.csv. Caches (delete to recompute, ~10 s):
series/nat_newnat_monthly_anom_glacw{,_ensmean_field}.npy.
"""
import glob
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
UNST = f'{ROOT}/data/unstacked'
NAT = f'{UNST}/lmr_seas_fullsplit_oldBE_newnat/ensemble'
HIST = f'{UNST}/lmr_seas_fullsplit_oldBE_BE_on_all/ensemble/tp_monthly_ens010.nc'
STATS = f'{ROOT}/round5/filtered_ens/ens_pf3.5_mf5_lam12/glacier_statistics_reg11.csv'
LMR = '/home/users/fmaussion/www_oggm/climate/lmr/LMR_Seasonal/tas_mean.nc'
Y1 = 1849           # last pre-1850 year
SEASONS = {'DJF': [12, 1, 2], 'MAM': [3, 4, 5], 'JJA': [6, 7, 8], 'SON': [9, 10, 11]}
DEC = xr.coders.CFDatetimeCoder(use_cftime=True)


def weights(lat, lon):
    st = pd.read_csv(STATS, index_col=0)
    w = np.zeros((len(lat), len(lon)))
    ilat = np.abs(st.cenlat.values[:, None] - lat).argmin(axis=1)
    ilon = np.abs(st.cenlon.values[:, None] - lon).argmin(axis=1)
    np.add.at(w, (ilat, ilon), st.rgi_area_km2.values)
    return w / w.sum()


def read_pre1850(f):
    """(lat, lon, year, month) array of years 1..Y1."""
    with xr.open_dataset(f, decode_times=DEC) as ds:
        assert ds.time.values[0].year == 1 and ds.time.values[0].month == 1
        a = ds.tas.values[:, :, :Y1 * 12]
    return a.reshape(a.shape[0], a.shape[1], Y1, 12)


with xr.open_dataset(HIST, decode_times=DEC) as ds:
    lat, lon = ds.lat.values, ds.lon.values
    h = ds.tas.sel(time=slice('1961', '1990'))
    clim = h.groupby('time.month').mean().transpose('lat', 'lon', 'month').values
W = weights(lat, lon)
print('glacier cells:', int((W > 0).sum()))

files = sorted(glob.glob(f'{NAT}/tp_nat_monthly_ens*.nc'))
cache = f'{HERE}/series/nat_newnat_monthly_anom_glacw.npy'
if not os.path.exists(cache):
    memb, tot = [], 0.
    with ProcessPoolExecutor(8) as ex:
        # per member: glacier-weighted monthly anomaly vs clim, (year, month)
        for a in ex.map(read_pre1850, files):
            a = a.astype(np.float64) - clim[:, :, None, :]
            memb.append(np.einsum('ij,ijym->ym', W, a))
            tot = tot + a
    memb = np.stack(memb)
    ensmean_field = tot / len(files)
    np.save(cache, memb)
    np.save(cache.replace('.npy', '_ensmean_field.npy'), ensmean_field)
memb = np.load(cache)                        # (member, year, month)
field = np.load(cache.replace('.npy', '_ensmean_field.npy'))   # (lat, lon, year, month)
years = np.arange(1, Y1 + 1)
print('members:', memb.shape[0])

# Ensemble mean, glacier-weighted, per month
ens = memb.mean(axis=0)                      # (year, month)


def seasonal_from_monthly(m):
    """(year, month) -> DataFrame of seasonal means, DJF with Dec of year-1."""
    df = {}
    for s, mo in SEASONS.items():
        if s == 'DJF':
            v = (np.r_[np.nan, m[:-1, 11]] + m[:, 0] + m[:, 1]) / 3
        else:
            v = m[:, [x - 1 for x in mo]].mean(axis=1)
        df[s] = v
    df['JJAS'] = m[:, 5:9].mean(axis=1)
    return pd.DataFrame(df, index=years)


ens_s = seasonal_from_monthly(ens)

# LMR Seasonal on the 1° cells
with xr.open_dataset(LMR, decode_times=DEC) as ds:
    l = ds.tas.sel(lat=slice(39, 53), lon=slice(0, 22)).load()
l = l.interp(lat=lat.astype(float), lon=lon.astype(float))
lw = (l * xr.DataArray(W, dims=('lat', 'lon'),
                       coords={'lat': l.lat, 'lon': l.lon})).sum(['lat', 'lon'])
lmr = {}
for s, mid in zip(['DJF', 'MAM', 'JJA', 'SON'], [1, 4, 7, 10]):
    t = lw.sel(time=lw.time.dt.month == mid)
    lmr[s] = pd.Series(t.values, index=t.time.dt.year.values)
lmr = pd.DataFrame(lmr)
lmr['JJAS'] = (3 * lmr.JJA + lmr.SON) / 4    # Sep is in SON
ref6190 = lmr.loc[1961:1990].mean()
print('LMR Seasonal glacier-weighted mean 1961-1990 (as delivered):')
print(ref6190.round(3).to_string())
print('... and 1900-1999:')
print(lmr.loc[1900:1999].mean().round(3).to_string())
lmr_r = lmr - ref6190                        # re-referenced to its own 1961-1990

# Within-season structure of the ensemble mean (are the 3 months equal?)
print('\nEnsemble-mean monthly anomaly, mean over 1500-1849, per month:')
print(pd.Series(ens[1499:].mean(axis=0), index=range(1, 13)).round(3).to_string())

rm = lambda x: x.rolling(31, center=True, min_periods=31).mean()
out = pd.DataFrame({f'ens_{s}': ens_s[s] for s in ens_s})
for s in lmr:
    out[f'lmr_{s}'] = lmr[s].reindex(years)
    out[f'lmr6190_{s}'] = lmr_r[s].reindex(years)
out['ens_JJAS_std_members'] = seasonal_from_monthly(memb.std(axis=0))['JJAS']
out.index.name = 'year'
out.round(4).to_csv(f'{HERE}/series/lmr_ens_baseline_seasonal.csv')

print('\n31-yr means, ens mean minus LMR (as delivered | re-ref 1961-1990), K:')
rows = []
for s in ['DJF', 'MAM', 'JJA', 'SON', 'JJAS']:
    e, a, b = rm(ens_s[s]), rm(lmr[s].reindex(years)), rm(lmr_r[s].reindex(years))
    p = slice(950, 1834)
    d1, d2 = (e - a).loc[p], (e - b).loc[p]
    r = e.loc[p].corr(a.loc[p])
    rows.append([s, d1.mean(), d1.std(), d2.mean(), d2.std(), r,
                 e.loc[p].std(), a.loc[p].std()])
print(pd.DataFrame(rows, columns=['season', 'diff', 'sd', 'diff_rr', 'sd_rr', 'r',
                                  'sd_ens', 'sd_lmr']).round(3).to_string(index=False))

# Figure: JJA and JJAS
fig, axes = plt.subplots(3, 1, figsize=(12, 11))
for ax, s in zip(axes[:2], ['JJA', 'JJAS']):
    ax.plot(years, ens_s[s], color='0.8', lw=0.5, label=f'ensemble mean (197), annual')
    ax.plot(years, rm(ens_s[s]), color='k', lw=2, label='ensemble mean, 31-yr')
    lab = 'LMR Seasonal' + (' (¾ JJA + ¼ SON)' if s == 'JJAS' else '')
    ax.plot(lmr.index, rm(lmr[s]), color='C3', lw=1.5, label=f'{lab}, 31-yr (as delivered)')
    ax.plot(lmr.index, rm(lmr_r[s]), color='C0', lw=1.5, ls='--',
            label=f'{lab}, 31-yr (re-ref. 1961–1990)')
    ax.axvspan(850, 900, color='0.9', zorder=0)
    ax.axhline(0, color='0.5', lw=0.5)
    ax.set_xlim(1, 2000)
    ax.set_ylim(-1.2, 0.8)
    ax.set_ylabel(f'{s} anomaly vs obs 1961–1990 (K)')
    ax.legend(loc='lower left', fontsize=8, ncol=2)
    ax.set_title(f'{s}, glacier-weighted: Mira NAT ensemble mean before 1850 vs LMR Seasonal')
ax = axes[2]
for s, c in zip(['DJF', 'MAM', 'JJA', 'SON'], ['C0', 'C2', 'C3', 'C1']):
    ax.plot(years, rm(ens_s[s]) - rm(lmr_r[s].reindex(years)), color=c, label=s)
ax.axhline(0, color='0.5', lw=0.5)
ax.set_xlim(1, 2000)
ax.set_ylabel('ens mean − LMR (re-ref.), 31-yr (K)')
ax.legend(ncol=4, fontsize=8)
ax.set_title('Difference per season')
fig.tight_layout()
fig.savefig(f'{HERE}/figs/lmr_ens_baseline.png', dpi=120)
print('wrote figs/lmr_ens_baseline.png')


# --- Second check: shared HIST 1850-1899 vs linear blend of central LMR into BE
OFFSET = -0.038     # ens mean - LMR JJA (re-ref 1961-1990), 31-yr, 950-1834
Wd = xr.DataArray(W, dims=('lat', 'lon'), coords={'lat': lat, 'lon': lon})
with xr.open_dataset(HIST, decode_times=DEC) as ds:
    t = ds.tas
    t = t - t.sel(time=slice('1961', '1990')).groupby('time.month').mean().sel(
        month=t.time.dt.month).drop_vars('month')
    t = t.where(t.time.dt.month.isin([6, 7, 8, 9]), drop=True).groupby('time.year').mean()
    hist = (t * Wd).sum(['lat', 'lon']).to_series()
be = pd.read_csv(f'{HERE}/series/tas_jjas_anom_1961-1990.csv', index_col=0)['berkeley-earth']
central = lmr_r.JJA + OFFSET
yb = np.arange(1850, 1900)
wb = 1 - (yb - 1850) / 50
blend = pd.Series(wb * central.reindex(yb).values + (1 - wb) * be.reindex(yb).values, index=yb)
rows = []
for dec in range(1820, 1910, 10):
    sl = slice(dec, dec + 9)
    rows.append([dec, hist.loc[sl].mean(), be.loc[sl].mean(), central.loc[sl].mean(),
                 blend.loc[sl].mean() if 1850 <= dec < 1900 else np.nan,
                 ens_s.JJA.loc[sl].mean() if dec < 1850 else np.nan])
tab = pd.DataFrame(rows, columns=['decade', 'hist_shared', 'be', 'lmr_central',
                                  'linear_blend', 'nat_ens_mean']).set_index('decade')
tab.round(3).to_csv(f'{HERE}/series/lmr_ens_baseline_blend.csv')
print('\nJJAS anomaly vs 1961-1990, decadal means (HIST before 1850 = strand 010 own LMR):')
print(tab.round(2).to_string())

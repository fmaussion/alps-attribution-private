"""Does Mira's ERA5-based HIST precip have the statistics of the random series?

Input (first attempt, delivered 2026-10-30):
  data/orig/era5_precip/P_monthly_ERA.nc  (lon, lat, month, year 0-2025, m/month)
It is meant to replace the HIST precip from 1940 on; before 1940 HIST keeps a
random LMR-type series, and all NAT members keep their own random series
(data/orig/lmr_seas_fullsplit_oldBE/P_monthly_ens###.nc, 197 members, same
grid and layout).

Compared, glacier-area weighted over the 0.25 deg cells with glaciers (round5
common subset, 3784 glaciers, nearest cell):
- ERA file 1940-2025 (the new part) vs ERA file 1-1939 (its random part)
  vs the 197 members over 1-1849, 1850-1939 and 1940-2025.
- Real ERA5 (OGGM flattened monthly tp, 1940-2025, same 0.25 deg points) as a
  reference for what the observations look like.
Statistics: monthly climatology (means per calendar month), seasonality
(amplitude, JJAS share), annual totals (mean, interannual std, lag-1
autocorrelation, skewness, std of 11-yr means, trend), monthly std per
calendar month, negative months, spatial coherence (regional std / mean
cell std) and the climatology per cell.

Outputs: figs/era5_precip_check.png, series/era5_precip_check_stats.csv,
series/era5_precip_check_clim.csv. Cache (delete to recompute, ~2 min with
8 procs): series/era5_precip_members_cache.npz.
"""
import glob
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from numpy.lib.stride_tricks import sliding_window_view

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ERA_FILE = f'{ROOT}/data/orig/era5_precip/P_monthly_ERA.nc'
MEMBERS = sorted(glob.glob(f'{ROOT}/data/orig/lmr_seas_fullsplit_oldBE/P_monthly_ens*.nc'))
ERA5 = ('/home/users/fmaussion/www_oggm/climate/era5/monthly/v1.2/flattened/'
        'era5_tp_global_monthly_1940_2025_flat_glaciers_v2026.01.14.nc')
STATS = f'{ROOT}/round5/filtered_ens/ens_pf3.5_mf5_lam12/glacier_statistics_reg11.csv'
CACHE = f'{HERE}/series/era5_precip_members_cache.npz'
PERIODS = {'1-1849': (1, 1849), '1850-1939': (1850, 1939), '1940-2025': (1940, 2025)}
Y0, Y1 = 1, 2025     # years kept (year 0 dropped, as in unstack.py)
YEARS = np.arange(Y0, Y1 + 1)


def read(f):
    """(lat, lon, year, month) in mm/month, years Y0..Y1."""
    with xr.open_dataset(f, decode_times=False) as ds:
        da = ds.P_monthly.transpose('lat', 'lon', 'year', 'month')
        assert int(ds.year[0]) == 0 and int(ds.year[-1]) == Y1
        return da.values[:, :, Y0:].astype(np.float64) * 1000, ds.lat.values, ds.lon.values


def weights(lat, lon):
    st = pd.read_csv(STATS, index_col=0)
    w = np.zeros((len(lat), len(lon)))
    ilat = np.abs(st.cenlat.values[:, None] - lat).argmin(axis=1)
    ilon = np.abs(st.cenlon.values[:, None] - lon).argmin(axis=1)
    np.add.at(w, (ilat, ilon), st.rgi_area_km2.values)
    return w / w.sum()


with xr.open_dataset(ERA_FILE, decode_times=False) as _ds:
    LAT, LON = _ds.lat.values, _ds.lon.values
W = weights(LAT, LON)
CELLS = np.where(W > 0)


def summarise(a):
    """Everything we need from one (lat, lon, year, month) array."""
    out = {'reg': np.einsum('ij,ijym->ym', W, a)}           # regional (year, month)
    out['neg'] = np.array([(a[CELLS][:, slice(y0 - Y0, y1 - Y0 + 1)] < 0).mean()
                           for y0, y1 in PERIODS.values()])
    clim, cstd, coh = [], [], []
    for y0, y1 in PERIODS.values():
        s = a[:, :, y0 - Y0:y1 - Y0 + 1]
        clim.append(s.mean(axis=2))                         # (lat, lon, month)
        ann = s.sum(axis=3)[CELLS]                          # (cells, years)
        cstd.append(ann.std(axis=1))
        r = np.corrcoef(ann)
        coh.append(np.median(r[np.triu_indices_from(r, 1)]))
    out['clim'] = np.stack(clim)                            # (period, lat, lon, month)
    out['cell_ann_std'] = np.stack(cstd)                    # (period, cells)
    out['cell_corr'] = np.array(coh)                        # median pairwise r
    return out


def member_job(f):
    a, _, _ = read(f)
    return summarise(a)


def ann_stats(reg, y0, y1):
    """Statistics of the regional series reg (year, month) over [y0, y1]."""
    s = reg[y0 - Y0:y1 - Y0 + 1]
    ann = s.sum(axis=1)
    clim = s.mean(axis=0)
    an = ann - ann.mean()
    lp11 = sliding_window_view(ann, 11).mean(axis=1)
    jjas = clim[5:9].sum() / clim.sum()
    return {
        'annual_mean': ann.mean(),
        'annual_std': ann.std(ddof=1),
        'annual_cv_%': 100 * ann.std(ddof=1) / ann.mean(),
        'annual_lag1': np.corrcoef(an[:-1], an[1:])[0, 1],
        'annual_skew': (an ** 3).mean() / an.std() ** 3,
        'std_11yr_means': lp11.std(ddof=1),
        'trend_per_century': np.polyfit(np.arange(len(ann)), ann, 1)[0] * 100,
        'season_amplitude': clim.max() - clim.min(),
        'wettest_month': int(clim.argmax()) + 1,
        'driest_month': int(clim.argmin()) + 1,
        'jjas_share_%': 100 * jjas,
        'monthly_std_median': np.median(s.std(axis=0, ddof=1)),
        'monthly_std_min': s.std(axis=0, ddof=1).min(),
        'monthly_std_max': s.std(axis=0, ddof=1).max(),
        'within_year_anom_std': (s - clim).std(axis=1).mean(),  # 0 = one anomaly per year
    }


def read_era5():
    """Real ERA5 at the glacier cells, regional (year, month) mm/month 1940-2025."""
    ds = xr.open_dataset(ERA5)
    plon = ds.longitude.values
    plon = np.where(plon > 180, plon - 360, plon)
    plat = ds.latitude.values
    reg = 0.
    for i, j in zip(*CELLS):
        k = np.where((np.abs(plat - LAT[i]) < 1e-3) & (np.abs(plon - LON[j]) < 1e-3))[0]
        assert len(k) == 1, (LAT[i], LON[j])
        s = ds.tp.isel(points=k[0]).to_series()
        mm = (s * 1000 * s.index.days_in_month).values.reshape(-1, 12)
        reg = reg + W[i, j] * mm
    return reg


if __name__ == '__main__':
    print('glacier cells:', len(CELLS[0]), ' members:', len(MEMBERS))

    era_a, _, _ = read(ERA_FILE)
    era = summarise(era_a)
    within = np.abs(era_a - era_a.mean(axis=3, keepdims=True)
                    - (era_a.mean(axis=2, keepdims=True)
                       - era_a.mean(axis=(2, 3), keepdims=True))).max()
    print(f'ERA file: max |deviation from clim(month) + a(year)| = {within:.2e} mm')
    del era_a

    if not os.path.exists(CACHE):
        with ProcessPoolExecutor(8) as ex:
            res = list(ex.map(member_job, MEMBERS))
        np.savez(CACHE, **{k: np.stack([r[k] for r in res]) for k in res[0]},
                 names=np.array([os.path.basename(f)[-6:-3] for f in MEMBERS]))
    mc = np.load(CACHE)
    names = mc['names']
    e5 = read_era5()

    # --- statistics table
    rows = []
    for p, (y0, y1) in PERIODS.items():
        ip = list(PERIODS).index(p)
        d = ann_stats(era['reg'], y0, y1)
        d.update(dataset='ERA file', period=p, neg_months_pct=100 * era['neg'][ip],
                 coherence_r=era['cell_corr'][ip],
                 reg_over_cell_std=d['annual_std'] / era['cell_ann_std'][ip].mean())
        rows.append(d)
        ms = []
        for k in range(len(names)):
            d = ann_stats(mc['reg'][k], y0, y1)
            d.update(neg_months_pct=100 * mc['neg'][k, ip], coherence_r=mc['cell_corr'][k, ip],
                     reg_over_cell_std=d['annual_std'] / mc['cell_ann_std'][k, ip].mean())
            ms.append(d)
        ms = pd.DataFrame(ms)
        for q, lab in [(0.05, 'members P5'), (0.5, 'members P50'), (0.95, 'members P95')]:
            d = ms.quantile(q).to_dict()
            d.update(dataset=lab, period=p)
            rows.append(d)
    d = ann_stats(np.r_[np.full((1940 - Y0, 12), np.nan), e5], 1940, 2025)
    d.update(dataset='real ERA5', period='1940-2025')
    rows.append(d)
    tab = pd.DataFrame(rows)
    tab = tab.set_index(['period', 'dataset'])
    tab.round(3).to_csv(f'{HERE}/series/era5_precip_check_stats.csv')
    with pd.option_context('display.width', 250, 'display.max_columns', 40):
        print(tab.T.round(2).to_string())

    # --- regional climatologies
    clim = {'ERA file 1940-2025': era['reg'][1940 - Y0:].mean(0),
            'ERA file 1-1939': era['reg'][:1940 - Y0].mean(0),
            'real ERA5 1940-2025': e5.mean(0)}
    mclim = {p: mc['reg'][:, y0 - Y0:y1 - Y0 + 1].mean(1) for p, (y0, y1) in PERIODS.items()}
    for p, v in mclim.items():
        clim[f'members P50 {p}'] = np.median(v, 0)
        clim[f'members P5 {p}'] = np.percentile(v, 5, 0)
        clim[f'members P95 {p}'] = np.percentile(v, 95, 0)
    clim = pd.DataFrame(clim, index=np.arange(1, 13)).T
    clim.round(1).to_csv(f'{HERE}/series/era5_precip_check_clim.csv')
    print(clim.round(1).to_string())

    # --- how the file's 1940-2025 part relates to real ERA5 (regional annual totals)
    f = era['reg'][1940 - Y0:].sum(-1)
    g = e5.sum(-1)
    hp = lambda x: x[5:-5] - sliding_window_view(x, 11).mean(axis=1)
    lpv = lambda x: sliding_window_view(x, 11).mean(axis=1)
    print(f'ERA file vs real ERA5, 1940-2025 annual: r {np.corrcoef(f, g)[0, 1]:.3f}; '
          f'11-yr high-pass r {np.corrcoef(hp(f), hp(g))[0, 1]:.3f}, '
          f'std {hp(f).std():.1f} vs {hp(g).std():.1f}; '
          f'11-yr means r {np.corrcoef(lpv(f), lpv(g))[0, 1]:.3f}')

    # --- per-cell climatology: ERA 1940-2025 / member median 1940-2025 (annual total)
    era_cell = era['clim'][2].sum(-1)
    mem_cell = np.median(mc['clim'][:, 2].sum(-1), 0)
    ratio = era_cell / mem_cell
    rc = ratio[CELLS]
    print(f'cell annual clim ratio ERA/members (1940-2025), glacier cells: '
          f'min {rc.min():.3f} median {np.median(rc):.3f} max {rc.max():.3f}; '
          f'weighted {np.sum(W[CELLS] * rc):.3f}')
    # seasonal shape per cell: max |share difference|
    sh_e = era['clim'][2] / era['clim'][2].sum(-1, keepdims=True)
    sh_m = np.median(mc['clim'][:, 2] / mc['clim'][:, 2].sum(-1, keepdims=True), 0)
    print(f'max |monthly share ERA - members| over glacier cells: '
          f'{100 * np.abs(sh_e - sh_m)[CELLS].max():.2f} %-points')

    # --- figure
    fig, axs = plt.subplots(2, 3, figsize=(16, 9))
    ax = axs[0, 0]
    m = np.arange(1, 13)
    v = mclim['1940-2025']
    ax.fill_between(m, np.percentile(v, 5, 0), np.percentile(v, 95, 0), color='C0', alpha=.25,
                    label='members 1940–2025 (P5–P95)')
    ax.plot(m, np.median(mclim['1-1849'], 0), 'C0--', label='members 1–1849 (median)')
    ax.plot(m, clim.loc['ERA file 1940-2025'], 'C3', lw=2, label='ERA file 1940–2025')
    ax.plot(m, clim.loc['ERA file 1-1939'], 'C3:', lw=2, label='ERA file 1–1939')
    ax.plot(m, clim.loc['real ERA5 1940-2025'], 'k', lw=1, label='real ERA5 1940–2025')
    ax.set_xticks(m)
    ax.set_xlabel('month')
    ax.set_ylabel('mm / month')
    ax.set_title('(a) monthly climatology (glacier weighted)')
    ax.legend(fontsize=8)

    ax = axs[0, 1]
    ann_m = mc['reg'].sum(-1)
    yrs = YEARS
    lp = lambda x: pd.Series(x).rolling(11, center=True).mean().values
    lpm = np.array([lp(x) for x in ann_m])
    sel = yrs >= 1800
    ax.fill_between(yrs[sel], np.nanpercentile(lpm, 5, 0)[sel], np.nanpercentile(lpm, 95, 0)[sel],
                    color='C0', alpha=.25, label='members, 11-yr mean (P5–P95)')
    ax.plot(yrs[sel], era['reg'].sum(-1)[sel], 'C3', lw=.6, alpha=.6, label='ERA file, annual')
    ax.plot(yrs[sel], lp(era['reg'].sum(-1))[sel], 'C3', lw=2, label='ERA file, 11-yr mean')
    e5a = e5.sum(-1)
    ax.plot(np.arange(1940, 2026), lp(e5a), 'k', lw=1.5, label='real ERA5, 11-yr mean')
    ax.axvline(1940, color='grey', ls=':')
    ax.set_ylabel('mm / yr')
    ax.set_title('(b) annual totals')
    ax.legend(fontsize=8)

    ax = axs[0, 2]
    im = ax.pcolormesh(LON, LAT, np.where(W > 0, ratio, np.nan), cmap='RdBu', vmin=0.8, vmax=1.2,
                       shading='nearest')
    ax.contour(LON, LAT, (W > 0).astype(float), levels=[.5], colors='k', linewidths=.3)
    plt.colorbar(im, ax=ax, label='ERA / member median')
    ax.set_title('(c) annual climatology 1940–2025, glacier cells')

    def boxpanel(ax, key, title, ylabel):
        data, labels = [], []
        for p, (y0, y1) in PERIODS.items():
            data.append([ann_stats(mc['reg'][k], y0, y1)[key] for k in range(len(names))])
            labels.append(f'members\n{p}')
        ax.boxplot(data, whis=(5, 95), showfliers=False)
        ax.set_xticks(np.arange(1, 4), labels, fontsize=8)
        for p, (y0, y1), ls in [('1940-2025', (1940, 2025), '-'), ('1-1939', (1, 1939), ':')]:
            ax.axhline(ann_stats(era['reg'], y0, y1)[key], color='C3', ls=ls, lw=2,
                       label=f'ERA file {p}')
        ax.axhline(ann_stats(np.r_[np.full((1940 - Y0, 12), np.nan), e5], 1940, 2025)[key],
                   color='k', lw=1, label='real ERA5')
        ax.set_title(title)
        ax.set_ylabel(ylabel)

    boxpanel(axs[1, 0], 'annual_std', '(d) interannual std of annual totals', 'mm / yr')
    axs[1, 0].legend(fontsize=8)
    boxpanel(axs[1, 1], 'std_11yr_means', '(e) std of 11-yr means', 'mm / yr')
    boxpanel(axs[1, 2], 'annual_lag1', '(f) lag-1 autocorrelation, annual', 'r')
    fig.suptitle('Mira ERA5 HIST precip (P_monthly_ERA.nc) vs the 197 member precip series; '
                 'boxes P5–P95 across members')
    fig.tight_layout()
    fig.savefig(f'{HERE}/figs/era5_precip_check.png', dpi=130)
    print('wrote figs/era5_precip_check.png')

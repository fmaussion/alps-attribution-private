"""Checks of the LMR ensemble of build_lmr_ens.py -> unstacked/lmr_ens_v20261105/checks/.

1. Noise structure of our members (scale 0) vs Mira's (members minus their mean): per-cell
   std, cross-cell r, EOF fractions, lag-1, skew, kurtosis; our ensemble mean vs her central.
2. Glacier-weighted JJAS: spread across members of n-yr means, 1500-1849, for Mira's 197,
   our scales and the LMR v2.1 MC runs -> spread_by_window.csv, figure lmr_ens_spread.png.
3. Precipitation (10 members): annual CV and the JJAS T / JJA P coupling, ours vs Mira-based
   HIST precip before 1850.
4. NAT / HIST cut files == their sources from 1850 (all NAT members, HIST).
Glacier-weighted JJAS series are cached in checks/jjas_glacw_<set>.csv.
"""
import os

import numpy as np
import pandas as pd
import xarray as xr
from scipy.stats import kurtosis, skew

import build_lmr_ens as b
import laprec_generator as g

CHK = f'{b.OUT}/checks'
P0, P1 = 1500, 1849
WINDOWS = [1, 11, 31, 51, 101]


def jjas_set(name, files):
    f = f'{CHK}/jjas_glacw_{name}.csv'
    if os.path.exists(f):
        return pd.read_csv(f, index_col=0) - 273.15
    df = pd.DataFrame({k: g.jjas_glacier_weighted(fn).loc[:P1] for k, fn in files.items()})
    df.to_csv(f)
    return df - 273.15


def spread(df, w):
    x = df.loc[P0 - w // 2:P1]
    m = x.rolling(w, center=True).mean().loc[P0 + w // 2:P1 - w // 2] if w > 1 else x.loc[P0:P1]
    return float(np.median(m.std(axis=1)))


def noise_stats(e):
    """e: (member, cell, year) deviations from the ensemble mean."""
    m, nc, ny = e.shape
    E = e.transpose(0, 2, 1).reshape(-1, nc)
    c = np.corrcoef(E.T)
    iu = np.triu_indices(nc, 1)
    lam = np.linalg.eigvalsh(np.cov(E.T))[::-1]
    l1 = np.mean([np.corrcoef(e[:, k, :-1].ravel(), e[:, k, 1:].ravel())[0, 1]
                  for k in range(nc)])
    return {'std_cell_median': np.median(E.std(axis=0)), 'r_cells_median': np.median(c[iu]),
            'r_cells_min': c[iu].min(), 'eof1': lam[0] / lam.sum(), 'eof2': lam[1] / lam.sum(),
            'eof3': lam[2] / lam.sum(), 'lag1': l1, 'skew': skew(E.ravel()),
            'kurtosis': kurtosis(E.ravel())}, c[iu]


def july(f, y0=P0, y1=P1):
    with xr.open_dataset(f, decode_times=b.TC) as ds:
        t = ds.tas.transpose('lat', 'lon', 'time')
        yr = ds['time.year'].values
        mo = ds['time.month'].values
        sel = (mo == 7) & (yr >= y0) & (yr <= y1)
        return t.values[:, :, sel].reshape(-1, sel.sum()).astype(np.float64)


def main():
    os.makedirs(CHK, exist_ok=True)
    mira = b.nat_members()
    ours = list(range(1, b.N_MEMBERS + 1))
    lines = []

    # 1. noise
    J_m = np.stack([july(b.NAT_T.format(m)) for m in mira])
    J_o = np.stack([july(f'{b.scale_dir(0.0)}/ensemble/tp_monthly_ens{i:03d}.nc') for i in ours])
    st_m, r_m = noise_stats(J_m - J_m.mean(axis=0))
    st_o, r_o = noise_stats(J_o - J_o.mean(axis=0))
    tab = pd.DataFrame({'mira': st_m, 'ours_mc0.0': st_o})
    tab.loc['r_of_cross_cell_r'] = [1., np.corrcoef(r_m, r_o)[0, 1]]
    d = J_o.mean(axis=0) - J_m.mean(axis=0)
    dl = pd.DataFrame(d.T).rolling(31, center=True).mean().dropna().values
    tab.loc['ensmean_diff_31yr_std'] = [0., dl.std()]
    tab.loc['ensmean_diff_31yr_maxabs'] = [0., np.abs(dl).max()]
    tab.round(4).to_csv(f'{CHK}/noise_structure.csv')
    lines.append('Noise structure (1500-1849, 112 cells):\n' + tab.round(3).to_string())

    # 2. spread of n-yr means
    sets = {'mira': jjas_set('mira', {f'ens{m:03d}': b.NAT_T.format(m) for m in mira})}
    for s in b.SCALES:
        sets[f'mc{s:.1f}'] = jjas_set(f'mc{s:.1f}', {
            f'ens{i:03d}': f'{b.scale_dir(s)}/ensemble/tp_monthly_ens{i:03d}.nc' for i in ours})
    mc = pd.read_csv(b.MC_CSV, index_col=0)
    sp = pd.DataFrame({k: [spread(v, w) for w in WINDOWS] for k, v in sets.items()},
                      index=pd.Index(WINDOWS, name='window_yr'))
    sp['lmr21_mcruns_annual'] = [spread(mc, w) for w in WINDOWS]
    sp.round(4).to_csv(f'{CHK}/spread_by_window.csv')
    lines.append('Across-member std of n-yr JJAS means (glacier-weighted, median over '
                 f'{P0}-{P1}), K:\n' + sp.round(3).to_string())
    lvl = pd.DataFrame({k: [v.loc[a:z].mean().mean() for a, z in [(1500, 1849), (1800, 1849)]]
                        for k, v in sets.items()}, index=['mean 1500-1849', 'mean 1800-1849'])
    q = pd.DataFrame({k: v.loc[1800:1849].mean().quantile([0.01, 0.05, 0.5, 0.95, 0.99]).values
                      for k, v in sets.items()}, index=['P1', 'P5', 'P50', 'P95', 'P99'])
    lines.append('JJAS level (°C) and quantiles of the members\' 1800-1849 means:\n'
                 + pd.concat([lvl, q]).round(3).to_string())

    # 3. precipitation
    pool = g.load_pool()
    st = pd.read_csv(g.STATS, index_col=0)
    lat, lon = pool.lat.values, pool.lon.values
    w = np.zeros((len(lat), len(lon)))
    il = np.abs(st.cenlat.values[:, None] - lat).argmin(axis=1)
    jl = np.abs(st.cenlon.values[:, None] - lon).argmin(axis=1)
    np.add.at(w, (il, jl), st.rgi_area_km2.values)
    w /= w.sum()

    def pstats(fp, t):
        with xr.open_dataset(fp, decode_times=b.TC) as ds:
            ds = ds.sel(time=(ds['time.year'] >= P0) & (ds['time.year'] <= P1))
            pr = ds.pr.transpose('time', 'lat', 'lon').values * 86400 * \
                ds['time.daysinmonth'].values[:, None, None]
        reg = np.einsum('ij,tij->t', w, pr).reshape(-1, 12)
        ann = reg.sum(axis=1)
        jja = reg[:, 5:8].sum(axis=1)
        ta = g.interannual(t).loc[P0:P1].values
        return ann.std() / ann.mean(), np.corrcoef(ta, jja)[0, 1], ann.mean()

    rows = {}
    for i in ours[:10]:
        rows[f'ours ens{i:03d}'] = pstats(f'{b.OUT}/precip/p_monthly_ens{i:03d}.nc',
                                          sets['mc0.0'][f'ens{i:03d}'])
    for m in mira[:10]:
        rows[f'mira ens{m:03d}'] = pstats(f'{g.OUT}/ensemble/p_monthly_ens{m:03d}.nc'
                                          if os.path.exists(f'{g.OUT}/ensemble/p_monthly_ens{m:03d}.nc')
                                          else b.NAT_P.format(m), sets['mira'][f'ens{m:03d}'])
    pt = pd.DataFrame(rows, index=['annual_cv', 'r_Tjjas_Pjja', 'annual_mm']).T
    pt.round(3).to_csv(f'{CHK}/precip_stats.csv')
    lines.append('Precipitation 1500-1849 (glacier-weighted), mean of 10 members:\n'
                 + pt.groupby(pt.index.str[:4]).mean().round(3).to_string())

    # 4. cut files
    bad = []
    for m in mira:
        for fin, fout, v in [(b.NAT_T.format(m), f'{b.OUT}/nat/ensemble/tp_nat_monthly_ens{m:03d}.nc', 'tas'),
                             (b.NAT_P.format(m), f'{b.OUT}/nat/ensemble/p_monthly_ens{m:03d}.nc', 'pr')]:
            with xr.open_dataset(fin, decode_times=b.TC) as a, xr.open_dataset(fout, decode_times=b.TC) as c:
                a = a[v].sel(time=a['time.year'] >= b.SPLIT)
                if not (np.array_equal(a.values, c[v].values) and (a.time.values == c.time.values).all()):
                    bad.append(fout)
    for fin, fout, v in [(b.HIST_T, f'{b.OUT}/hist/tp_monthly.nc', 'tas'),
                         (b.HIST_P, f'{b.OUT}/hist/p_monthly.nc', 'pr')]:
        with xr.open_dataset(fin, decode_times=b.TC) as a, xr.open_dataset(fout, decode_times=b.TC) as c:
            a = a[v].sel(time=a['time.year'] >= b.SPLIT)
            if not np.array_equal(a.values, c[v].values):
                bad.append(fout)
    lines.append(f'NAT / HIST cut files == sources from {b.SPLIT}: '
                 + ('all OK' if not bad else f'MISMATCH {bad}'))

    txt = '\n\n'.join(lines)
    with open(f'{CHK}/summary.txt', 'w') as f:
        f.write(txt + '\n')
    print(txt)
    figure(sets, sp)


def figure(sets, sp):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    blues = {'mc0.0': '#9ecae1', 'mc1.0': '#3182bd', 'mc1.5': '#08306b'}
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5), gridspec_kw={'width_ratios': [2, 1]})
    ax = axs[0]
    mi = sets['mira'].loc[1000:1849].rolling(31, center=True).mean()
    ax.fill_between(mi.index, mi.quantile(0.05, axis=1), mi.quantile(0.95, axis=1),
                    color='0.8', lw=0, label="Mira's 197, P5-P95")
    for k in ['mc0.0', 'mc1.5']:
        x = sets[k].loc[1000:1849].rolling(31, center=True).mean()
        ax.plot(x.index, x.quantile(0.05, axis=1), color=blues[k], lw=1.5,
                label=f'ours {k}, P5 / P95')
        ax.plot(x.index, x.quantile(0.95, axis=1), color=blues[k], lw=1.5)
    ax.plot(mi.index, mi.median(axis=1), color='0.3', lw=1, label='median (Mira)')
    ax.set_xlim(1000, 1849)
    ax.set_ylabel('JJAS T, glacier-weighted, 31-yr mean (°C)')
    ax.set_title('(a) Member range, 31-yr means', loc='left')
    ax.legend(frameon=False, fontsize=8, loc='upper right')
    ax = axs[1]
    for k, c in [('mira', '0.5')] + list(blues.items()):
        ax.plot(sp.index, sp[k], marker='o', ms=4, lw=1.5, color=c, label=k)
    ax.plot(sp.index, sp['lmr21_mcruns_annual'], marker='s', ms=4, lw=1.5, ls='--',
            color='#d95f02', label='LMR v2.1 MC runs')
    ax.set_xscale('log')
    ax.set_xticks(sp.index)
    ax.set_xticklabels(sp.index)
    ax.set_xlabel('averaging window (yr)')
    ax.set_ylabel('std across members (K)')
    ax.set_title(f'(b) Spread of n-yr means, {P0}-{P1}', loc='left')
    ax.legend(frameon=False, fontsize=8)
    for a in axs:
        a.grid(alpha=0.3, lw=0.5)
        a.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(f'{CHK}/lmr_ens_spread.png', dpi=130)


if __name__ == '__main__':
    main()

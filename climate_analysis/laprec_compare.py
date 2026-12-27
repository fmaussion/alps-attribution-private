"""LAPrec vs real ERA5 vs Mira's ERA5-based file vs the random member precip.

Glacier-area weighted regional series (round5 common subset, 3784 glaciers):
- LAPrec1871 v1.3 (laprec.py), two ways: the mean of the 5 km cells inside
  each 0.25 deg forcing cell (the scale of the forcing), and the 5 km cell
  nearest each glacier;
- real ERA5 (OGGM flattened monthly tp) and Mira's P_monthly_ERA.nc, at the
  0.25 deg glacier cells, as in era5_precip_check.py;
- the 197 random member series (cache of era5_precip_check.py).
Statistics over the common period 1940-2023 (LAPrec also 1871-2023), and the
correlations of every dataset with LAPrec (0.25 deg) over 1940-2023.
Levels differ between datasets (resolution, gauge undercatch, model), so the
variability is also given relative to each dataset's own 1961-1990 mean.

Outputs: figs/laprec_compare.png, series/laprec_compare_{stats,corr,clim}.csv
Usage: python laprec_compare.py   (~1 min; needs the era5_precip_check cache)
"""
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from numpy.lib.stride_tricks import sliding_window_view

import laprec
from era5_precip_check import (CACHE, CELLS, ERA_FILE, HERE, LAT, LON, STATS, W,
                               Y0 as MY0, read, read_era5)

P0, P1 = 1940, 2023          # common period
REF = (1961, 1990)


def to_frame(reg, y0):
    """(year, month) array starting in y0 -> DataFrame indexed by year."""
    return pd.DataFrame(reg, index=np.arange(y0, y0 + len(reg)), columns=range(1, 13))


def stats(df, p0, p1):
    s = df.loc[p0:p1]
    ann = s.sum(axis=1)
    ref = df.loc[REF[0]:REF[1]].sum(axis=1).mean()
    an = (ann - ann.mean()).values
    clim = s.mean()
    djf = (s[12].shift(1) + s[1] + s[2]).dropna()
    jja = s[[6, 7, 8]].sum(axis=1)
    lp = sliding_window_view(ann.values, 11).mean(axis=1)
    rel_m = (s / s.mean() - 1)               # monthly anomaly, relative
    return {
        'annual_mean_mm': ann.mean(),
        'annual_cv_%': 100 * ann.std(ddof=1) / ann.mean(),
        'annual_lag1': np.corrcoef(an[:-1], an[1:])[0, 1],
        'std_11yr_means_%': 100 * lp.std(ddof=1) / ann.mean(),
        'trend_%_per_century': 100 * 100 * np.polyfit(ann.index, ann.values, 1)[0] / ref,
        'djf_cv_%': 100 * djf.std() / djf.mean(),
        'jja_cv_%': 100 * jja.std() / jja.mean(),
        'monthly_cv_median_%': 100 * np.median(s.std() / s.mean()),
        'within_year_anom_std_%': 100 * (rel_m.sub(rel_m.mean(axis=1), axis=0)).std(axis=1).mean(),
        'season_amplitude_%': 100 * (clim.max() - clim.min()) / clim.mean(),
        'wettest_month': int(clim.idxmax()),
        'driest_month': int(clim.idxmin()),
        'jjas_share_%': 100 * clim[[6, 7, 8, 9]].sum() / clim.sum(),
        'djf_share_%': 100 * clim[[12, 1, 2]].sum() / clim.sum(),
    }


def series_for_corr(df):
    s = df.loc[P0:P1]
    ann = s.sum(axis=1)
    hp = ann.values[5:-5] - sliding_window_view(ann.values, 11).mean(axis=1)
    djf = (s[12].shift(1) + s[1] + s[2]).iloc[1:]
    return {'annual': ann.values, 'annual_11yr_highpass': hp,
            'annual_11yr_mean': sliding_window_view(ann.values, 11).mean(axis=1),
            'DJF': djf.values, 'JJA': s[[6, 7, 8]].sum(axis=1).values,
            'monthly_anom': (s - s.mean()).values.ravel()}


if __name__ == '__main__':
    # --- regional series
    a, _, _ = read(ERA_FILE)
    mira = to_frame(np.einsum('ij,ijym->ym', W, a), MY0)
    del a
    era5 = to_frame(read_era5(), 1940)

    lp, lplon, lplat, _ = laprec.load()
    clat, clon = LAT[CELLS[0]], LON[CELLS[1]]
    box = laprec.box_series(lp, lplon, lplat, clat, clon)          # (cell, yr, mo)
    lp_box = to_frame(np.einsum('c,cym->ym', W[CELLS], box), laprec.Y0)
    st = pd.read_csv(STATS, index_col=0)
    near = laprec.nearest_series(lp, lplon, lplat, st.cenlat.values, st.cenlon.values)
    w = st.rgi_area_km2.values / st.rgi_area_km2.sum()
    lp_5k = to_frame(np.einsum('g,gym->ym', w, near), laprec.Y0)
    del lp, near

    mc = np.load(CACHE)
    members = [to_frame(r, MY0) for r in mc['reg']]

    data = {'LAPrec 0.25°': lp_box, 'LAPrec 5 km': lp_5k, 'ERA5 (original)': era5,
            'ERA5 (Mira)': mira}

    # --- statistics
    rows = {}
    for k, df in data.items():
        rows[(k, f'{P0}-{P1}')] = stats(df, P0, P1)
    for k in ['LAPrec 0.25°', 'LAPrec 5 km']:
        rows[(k, '1871-2023')] = stats(data[k], 1871, 2023)
        rows[(k, '1871-1939')] = stats(data[k], 1871, 1939)
    ms = pd.DataFrame([stats(m, P0, P1) for m in members])
    for q, lab in [(0.05, 'P5'), (0.5, 'P50'), (0.95, 'P95')]:
        rows[(f'members {lab}', f'{P0}-{P1}')] = ms.quantile(q).to_dict()
    tab = pd.DataFrame(rows)
    tab.round(3).to_csv(f'{HERE}/series/laprec_compare_stats.csv')
    with pd.option_context('display.width', 250, 'display.max_columns', 20):
        print(tab.round(2).to_string())

    # --- correlations with LAPrec 0.25 deg, 1940-2023
    ref = series_for_corr(lp_box)
    corr = {}
    for k in ['LAPrec 5 km', 'ERA5 (original)', 'ERA5 (Mira)']:
        o = series_for_corr(data[k])
        corr[k] = {c: np.corrcoef(ref[c], o[c])[0, 1] for c in ref}
    mcorr = pd.DataFrame([{c: np.corrcoef(ref[c], series_for_corr(m)[c])[0, 1] for c in ref}
                          for m in members])
    corr['members P5'] = mcorr.quantile(0.05).to_dict()
    corr['members P95'] = mcorr.quantile(0.95).to_dict()
    corr = pd.DataFrame(corr).T
    corr.round(3).to_csv(f'{HERE}/series/laprec_compare_corr.csv')
    print('\nCorrelation with LAPrec 0.25°, 1940-2023:')
    print(corr.round(2).to_string())

    # --- climatologies
    clim = {}
    for k, df in data.items():
        clim[f'{k} 1961-1990'] = df.loc[1961:1990].mean()
        clim[f'{k} 2000-2020'] = df.loc[2000:2020].mean()
    clim['LAPrec 0.25° 1871-1900'] = lp_box.loc[1871:1900].mean()
    clim['members P50 1940-2023'] = pd.concat([m.loc[P0:P1].mean() for m in members], axis=1).median(axis=1)
    clim = pd.DataFrame(clim).T
    clim.round(1).to_csv(f'{HERE}/series/laprec_compare_clim.csv')
    print(clim.round(0).to_string())

    # --- figure
    col = {'LAPrec 0.25°': 'C2', 'LAPrec 5 km': 'C8', 'ERA5 (original)': 'k', 'ERA5 (Mira)': 'C3'}
    fig, axs = plt.subplots(2, 3, figsize=(17, 9.5))
    mo = np.arange(1, 13)
    ml = ['J', 'F', 'M', 'A', 'M', 'J', 'J', 'A', 'S', 'O', 'N', 'D']

    ax = axs[0, 0]
    mcl = np.array([m.loc[2000:2020].mean().values for m in members])
    ax.fill_between(mo, np.percentile(mcl, 5, 0), np.percentile(mcl, 95, 0), color='C0',
                    alpha=.25, label='random members (P5–P95)')
    for k, df in data.items():
        ax.plot(mo, df.loc[2000:2020].mean(), color=col[k], lw=2, label=k)
        ax.plot(mo, df.loc[1940:1960].mean(), color=col[k], lw=1, ls='--')
    ax.set_xticks(mo, ml)
    ax.set_ylabel('mm / month')
    ax.set_title('(a) annual cycle, 2000–2020 (dashed: 1940–1960)')
    ax.legend(fontsize=8)

    ax = axs[0, 1]
    for k, df in data.items():
        c = df.loc[1961:1990].mean()
        ax.plot(mo, 100 * c / c.sum(), color=col[k], lw=2, label=k)
    c = np.array([m.loc[1961:1990].mean().values for m in members])
    c = 100 * c / c.sum(1, keepdims=True)
    ax.fill_between(mo, np.percentile(c, 5, 0), np.percentile(c, 95, 0), color='C0', alpha=.25)
    ax.set_xticks(mo, ml)
    ax.set_ylabel('% of the annual total')
    ax.set_title('(b) seasonal shape, 1961–1990')

    def rel11(df):
        ann = df.sum(axis=1)
        ann = 100 * (ann / ann.loc[REF[0]:REF[1]].mean() - 1)
        return ann.rolling(11, center=True).mean()

    ax = axs[0, 2]
    mr = pd.concat([rel11(m).loc[1871:] for m in members], axis=1)
    ax.fill_between(mr.index, mr.quantile(.05, axis=1), mr.quantile(.95, axis=1), color='C0',
                    alpha=.25, label='random members, P5–P95')
    for k, df in data.items():
        r = rel11(df).loc[1871:]
        ax.plot(r.index, r, color=col[k], lw=2, label=k)
    ax.axhline(0, color='grey', lw=.5)
    ax.set_ylabel('% of 1961–1990 mean')
    ax.set_title('(c) annual totals, 11-yr running mean')
    ax.legend(fontsize=8)

    ax = axs[1, 0]
    for k in ['LAPrec 0.25°', 'ERA5 (original)', 'ERA5 (Mira)']:
        df = data[k]
        d = df[12].shift(1) + df[1] + df[2]
        d = 100 * (d / d.loc[REF[0]:REF[1]].mean() - 1)
        ax.plot(d.loc[1872:], color=col[k], lw=1, alpha=.8, label=k)
    ax.axhline(0, color='grey', lw=.5)
    ax.set_ylabel('% of 1961–1990 mean')
    ax.set_title('(d) winter (DJF) precipitation')
    ax.legend(fontsize=8)

    ax = axs[1, 1]
    keys = ['annual_cv_%', 'djf_cv_%', 'jja_cv_%', 'monthly_cv_median_%', 'std_11yr_means_%']
    labs = ['annual', 'DJF', 'JJA', 'single\nmonth', '11-yr\nmeans']
    x = np.arange(len(keys))
    ax.vlines(x, ms[keys].quantile(.05), ms[keys].quantile(.95), color='C0', lw=8, alpha=.3,
              label='random members (P5–P95)')
    for i, k in enumerate(data):
        ax.plot(x + (i - 1.5) * 0.12, [tab[(k, f'{P0}-{P1}')][q] for q in keys], 'o',
                color=col[k], label=k)
    ax.set_xticks(x, labs)
    ax.set_ylabel('coefficient of variation (%)')
    ax.set_title(f'(e) variability, {P0}–{P1}')
    ax.legend(fontsize=8)

    ax = axs[1, 2]
    cc = ['annual', 'annual_11yr_highpass', 'annual_11yr_mean', 'DJF', 'JJA', 'monthly_anom']
    cl = ['annual', 'annual\n< 11 yr', 'annual\n11-yr means', 'DJF', 'JJA', 'monthly\nanomalies']
    x = np.arange(len(cc))
    ax.vlines(x, corr.loc['members P5', cc], corr.loc['members P95', cc], color='C0', lw=8,
              alpha=.3, label='random members (P5–P95)')
    for i, k in enumerate(['LAPrec 5 km', 'ERA5 (original)', 'ERA5 (Mira)']):
        ax.plot(x + (i - 1) * 0.15, corr.loc[k, cc], 'o', color=col[k], label=k)
    ax.axhline(0, color='grey', lw=.5)
    ax.set_xticks(x, cl, fontsize=8)
    ax.set_ylabel('r')
    ax.set_title(f'(f) correlation with LAPrec 0.25°, {P0}–{P1}')
    ax.legend(fontsize=8)
    fig.suptitle('Precipitation over the Alpine glaciers (glacier-area weighted, RGI 11-01)')
    fig.tight_layout()
    fig.savefig(f'{HERE}/figs/laprec_compare.png', dpi=130)
    print('wrote figs/laprec_compare.png')

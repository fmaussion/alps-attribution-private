"""AdaPBS calibrations vs WGMS annual mass balance (variability and trend).

For the 32 glaciers of wgms_ids.txt (11-01, >= 20 WGMS annual balances).
Model annual balance from the transient runs, i.e. including dynamics:
    B(Y) = rho_ice * (V(Y+1) - V(Y)) / mean(A(Y), A(Y+1))     [kg m-2 = mm w.e.]
with OGGM's hydrological years (hydro_month_nh = 10: model year Y = Oct Y-1
to Sep Y = the WGMS year). No firn in these runs, mass = 900 x volume.

Compared on each glacier's common years (WGMS years <= 2024):
- std of the linearly detrended series (variability), ratio model / obs;
- linear trend (mm w.e. per decade);
- r of the detrended series (only the temperature part can match: the HIST
  precip after 1850 is ens148's LMR series, not observed).

Sources: per AdaPBS run (one per prior) the top-weighted particle, plus
weighted quantiles over all particles; and the round5 dynamic melt_f
calibration of the same gdirs (melt_f only), for reference.

Is the WGMS variability informative about prcp_fac? Among the particles that
fit the three targets loosely (dmdtda within 1 Hugonnet sigma, area within
10%, volume within 30%), the std ratio is regressed on prcp_fac;
pf_star = the prcp_fac where the ratio is 1.

    python wgms_compare.py [tag ...]     # default: wgms_pf35 wgms_pf25
-> wgms_compare/{series.csv, stats.csv, particles_pf.csv, summary.csv, *.png}
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, os.environ.get('WGMS_OUT', 'wgms_compare'))
os.makedirs(OUT, exist_ok=True)
TAGS = sys.argv[1:] or ['wgms_pf35', 'wgms_pf25']
R5 = os.path.join(HERE, '..', 'round5', 'output', '{}_ys1500', 'hist_dyn_calib_reg11.nc')
RHO = 900.
YMAX = 2024
MIN_N = 15            # minimum common years for the statistics
IDS = [l.strip() for l in open(os.path.join(HERE, 'wgms_ids.txt')) if l.strip()]


def wgms_obs():
    from oggm import cfg, utils
    cfg.initialize(logging_level='CRITICAL')
    links, d = utils.get_wgms_files()
    out = {}
    for _, r in links.iterrows():
        if r.RGI60_ID in IDS and r.RGI60_ID not in out:
            df = pd.read_csv(os.path.join(d, f'mbdata_WGMS-{int(r.WGMS_ID):05d}.csv'))
            s = df.set_index('YEAR').ANNUAL_BALANCE.dropna()
            out[r.RGI60_ID] = (r.NAME.strip(), s[s.index <= YMAX].astype(float))
    return out


def annual_mb(vol_km3, area_km2, years):
    """B(Y) for Y = years[:-1], mm w.e.; vol/area at the start of each year."""
    vol, area = np.asarray(vol_km3, float), np.asarray(area_km2, float)
    a = 0.5 * (area[..., :-1] + area[..., 1:])
    with np.errstate(invalid='ignore', divide='ignore'):
        b = RHO * 1e3 * np.diff(vol, axis=-1) / a
    return pd.Series(b, index=years[:-1]) if b.ndim == 1 else (b, years[:-1])


def stats(model, obs):
    """Detrended std, trend (per decade) and detrended r on the common years."""
    yrs = obs.index.intersection(model.dropna().index)
    if len(yrs) < MIN_N:
        return None
    x = np.asarray(yrs, float)
    o, m = obs.loc[yrs].values, model.loc[yrs].values
    po, pm = np.polyfit(x, o, 1), np.polyfit(x, m, 1)
    ro, rm = o - np.polyval(po, x), m - np.polyval(pm, x)
    return dict(n=len(yrs), y0=int(x.min()), y1=int(x.max()),
                std_obs=ro.std(ddof=1), std_mod=rm.std(ddof=1),
                std_ratio=rm.std(ddof=1) / ro.std(ddof=1),
                trend_obs=po[0] * 10, trend_mod=pm[0] * 10,
                mean_obs=o.mean(), mean_mod=m.mean(),
                r_detr=np.corrcoef(ro, rm)[0, 1])


def wq(x, w, q):
    ok = np.isfinite(x) & (w > 0)
    x, w = x[ok], w[ok]
    o = np.argsort(x)
    cw = np.cumsum(w[o]) - 0.5 * w[o]
    return np.interp(q, cw / w.sum(), x[o])


obs = wgms_obs()
rows, series, prow = [], [], []
for tag in TAGS:
    files = sorted(glob.glob(os.path.join(HERE, f'out_{tag}', 'RGI60-*.nc')))
    exp, tree = None, None
    for f in files:
        ds = xr.open_dataset(f)
        rid = ds.attrs['rgi_id']
        if rid not in obs:
            continue
        exp = ds.attrs.get('exp', 'sw_pf3.5_mf5_lam12')
        tree = ds.attrs.get('tree', 'lmr_gdirs_v7_202610')
        name, o = obs[rid]
        years = ds.time.values.astype(int)
        b, by = annual_mb(ds.volume_km3.values, ds.area_km2.values, years)
        w = np.nan_to_num(ds.weight.values)
        i = int(np.argmax(w))
        top = pd.Series(b[i], index=by)
        st = stats(top, o)
        if st is None:
            continue
        # every particle: std ratio, trend
        per = [stats(pd.Series(b[k], index=by), o) for k in range(len(w))]
        sr = np.array([p['std_ratio'] if p else np.nan for p in per])
        tr = np.array([p['trend_mod'] if p else np.nan for p in per])
        rr = np.array([p['r_detr'] if p else np.nan for p in per])
        st.update(source=f'{tag} top', tag=tag, exp=exp, rgi_id=rid, name=name,
                  rgi_area_km2=float(ds.obs[1]),
                  melt_f=float(ds.melt_f[i]), prcp_fac=float(ds.prcp_fac[i]),
                  temp_bias=float(ds.temp_bias[i]),
                  prcp_fac_static=float(eval(ds.attrs['static'])['prcp_fac']),
                  std_ratio_w16=wq(sr, w, 0.16), std_ratio_w50=wq(sr, w, 0.5),
                  std_ratio_w84=wq(sr, w, 0.84),
                  trend_w16=wq(tr, w, 0.16), trend_w84=wq(tr, w, 0.84),
                  r_detr_w50=wq(rr, w, 0.5))
        # loosely acceptable particles: does the std constrain prcp_fac?
        p, ob, er = ds.pred.values, ds.obs.values, ds.obs_err.values
        ok = ((np.abs(p[:, 0] - ob[0]) < 5 * er[0]) & (np.abs(p[:, 1] / ob[1] - 1) < 0.1)
              & (np.abs(p[:, 2] / ob[2] - 1) < 0.3) & np.isfinite(sr))
        pfs = ds.prcp_fac.values
        st['n_ok'] = int(ok.sum())
        if ok.sum() >= 10 and np.ptp(pfs[ok]) > 0.2:
            c = np.polyfit(pfs[ok], sr[ok], 1)
            st['pf_slope'] = c[0]
            st['pf_star'] = (1 - c[1]) / c[0] if c[0] != 0 else np.nan
            st['r_pf_std'] = np.corrcoef(pfs[ok], sr[ok])[0, 1]
            st['pf_ok_min'], st['pf_ok_max'] = pfs[ok].min(), pfs[ok].max()
            for k in np.where(ok)[0]:
                prow.append(dict(tag=tag, rgi_id=rid, prcp_fac=pfs[k],
                                 melt_f=float(ds.melt_f[k]), temp_bias=float(ds.temp_bias[k]),
                                 std_ratio=sr[k], trend=tr[k], weight=w[k]))
        rows.append(st)
        series.append(pd.DataFrame({'rgi_id': rid, 'source': f'{tag} top', 'year': by, 'mb': b[i]}))
    # round5 dyn calibration (melt_f only) of the same gdirs
    if exp and tree.startswith('lmr_gdirs_v7') and os.path.exists(R5.format(exp)) \
            and f'round5 {exp}' not in {r['source'] for r in rows}:
        r5 = xr.open_dataset(R5.format(exp))
        yrs = r5.time.values.astype(int)
        for rid in IDS:
            if rid not in obs or rid not in r5.rgi_id:
                continue
            g = r5.sel(rgi_id=rid)
            mb = annual_mb(g.volume.values * 1e-9, g.area.values * 1e-6, yrs)
            st = stats(mb, obs[rid][1])
            if st is None:
                continue
            st.update(source=f'round5 {exp}', tag=f'r5_{tag}', exp=exp, rgi_id=rid,
                      name=obs[rid][0], rgi_area_km2=float(g.area.sel(time=2004)) * 1e-6)
            rows.append(st)
            series.append(pd.DataFrame({'rgi_id': rid, 'source': f'round5 {exp}',
                                        'year': yrs[:-1], 'mb': mb.values}))
for rid, (name, o) in obs.items():
    series.append(pd.DataFrame({'rgi_id': rid, 'source': 'WGMS', 'year': o.index, 'mb': o.values}))

S = pd.DataFrame(rows)
S.to_csv(os.path.join(OUT, 'stats.csv'), index=False)
pd.concat(series).to_csv(os.path.join(OUT, 'series.csv'), index=False)
P = pd.DataFrame(prow)
P.to_csv(os.path.join(OUT, 'particles_pf.csv'), index=False)

# summary: glaciers common to all sources
common = set.intersection(*[set(g.rgi_id) for _, g in S.groupby('source')])
C = S[S.rgi_id.isin(common)]
summ = C.groupby('source').agg(
    n=('rgi_id', 'size'),
    std_ratio_median=('std_ratio', 'median'),
    std_ratio_p25=('std_ratio', lambda x: x.quantile(0.25)),
    std_ratio_p75=('std_ratio', lambda x: x.quantile(0.75)),
    std_within_20pct=('std_ratio', lambda x: (np.abs(x - 1) < 0.2).mean()),
    trend_obs_median=('trend_obs', 'median'), trend_mod_median=('trend_mod', 'median'),
    trend_ratio_median=('trend_mod', lambda x: np.nan),
    bias_median=('mean_mod', 'median'), mean_obs_median=('mean_obs', 'median'),
    r_detr_median=('r_detr', 'median'), prcp_fac_median=('prcp_fac', 'median'))
for src, g in C.groupby('source'):
    summ.loc[src, 'trend_ratio_median'] = (g.trend_mod / g.trend_obs).median()
    summ.loc[src, 'trend_r'] = np.corrcoef(g.trend_obs, g.trend_mod)[0, 1]
    summ.loc[src, 'std_r'] = np.corrcoef(g.std_obs, g.std_mod)[0, 1]
summ.to_csv(os.path.join(OUT, 'summary.csv'))
pd.set_option('display.width', 250)
print(f'{len(common)} glaciers common to all sources')
print(summ.round(2).T.to_string())

# per-glacier table
cols = ['name', 'rgi_area_km2', 'n', 'std_obs', 'std_mod', 'std_ratio', 'trend_obs', 'trend_mod',
        'r_detr', 'prcp_fac', 'prcp_fac_static', 'pf_star', 'n_ok']
for src, g in C.groupby('source'):
    print(f'\n== {src}')
    print(g.sort_values('rgi_area_km2', ascending=False)[[c for c in cols if c in g]].round(2)
          .to_string(index=False))

# figures
srcs = sorted(C.source.unique(), key=lambda s: (not s.startswith('wgms'), s))
cols_ = dict(zip(srcs, ['C0', 'C1', 'C7', 'C5', 'C2', 'C3']))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
for src in srcs:
    g = C[C.source == src]
    mk = 'o' if 'top' in src else 'x'
    ax[0].scatter(g.std_obs, g.std_mod, c=cols_[src], marker=mk, label=src, alpha=0.8)
    ax[1].scatter(g.trend_obs, g.trend_mod, c=cols_[src], marker=mk, label=src, alpha=0.8)
for a, lab in [(ax[0], 'detrended std (mm w.e.)'), (ax[1], 'trend (mm w.e. per decade)')]:
    lo, hi = np.nanmin([a.get_xlim(), a.get_ylim()]), np.nanmax([a.get_xlim(), a.get_ylim()])
    a.plot([lo, hi], [lo, hi], 'k-', lw=0.8)
    a.set_xlabel(f'WGMS {lab}'); a.set_ylabel(f'model {lab}')
ax[0].legend(fontsize=8)
ax[0].set_title('(a) interannual variability'); ax[1].set_title('(b) trend over the common years')
if len(P):
    for tag in TAGS:
        c = cols_.get(f'{tag} top', 'C0')
        g = P[P.tag == tag]
        ax[2].scatter(g.prcp_fac, g.std_ratio, s=4, c=c, alpha=0.25, label=f'{tag} acceptable particles')
        t = C[C.source == f'{tag} top']
        ax[2].scatter(t.prcp_fac, t.std_ratio, s=30, c=c, edgecolor='k', label=f'{tag} top particle')
    ax[2].axhline(1, c='k', lw=0.8)
    ax[2].set_xlabel('prcp_fac'); ax[2].set_ylabel('std ratio model / WGMS')
    ax[2].set_title('(c) variability vs prcp_fac'); ax[2].legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'wgms_std_trend.png'), dpi=150)

# series of a few long records
show = [r for r in ['RGI60-11.00804', 'RGI60-11.00843', 'RGI60-11.00897', 'RGI60-11.00787',
                    'RGI60-11.03674', 'RGI60-11.01450'] if r in common]
Ser = pd.concat(series)
fig, axs = plt.subplots(len(show), 1, figsize=(11, 2.3 * len(show)), sharex=True)
for a, rid in zip(np.atleast_1d(axs), show):
    for src in ['WGMS'] + srcs:
        g = Ser[(Ser.rgi_id == rid) & (Ser.source == src)]
        g = g[(g.year >= 1915) & (g.year <= YMAX)]
        a.plot(g.year, g.mb, c='k' if src == 'WGMS' else cols_[src], lw=1.6 if src == 'WGMS' else 1,
               label=src, alpha=1 if src == 'WGMS' else 0.8)
    a.axhline(0, c='grey', lw=0.5)
    a.set_title(f'{obs[rid][0]} ({rid})', fontsize=9, loc='left')
    a.set_ylabel('mm w.e.')
np.atleast_1d(axs)[0].legend(fontsize=7, ncol=3)
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'wgms_series.png'), dpi=130)
print('figures in', OUT)

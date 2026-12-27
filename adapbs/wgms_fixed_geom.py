"""WGMS annual mass balance: transient HIST run vs fixed-geometry mass balance (trend, variability).

Question: does the transient run (geometry evolves) reproduce the observed MB trends better
than OGGM's mass balance on a fixed (RGI-date) geometry, which is what a "static" glacier
model would give?

Glaciers: the 32 of wgms_ids.txt (11-01, >= 20 WGMS annual balances, none in 11-02).
Climate: climate_historical of the round 7 gdirs = HIST ens010 (T: BE_on_all strand, P:
LAPrec from 1900). All three model series use exactly this climate; only the geometry and
the parameters differ.

Sources (all calibrated to Hugonnet 2000-2020 on their own geometry):
- transient:     the round 7 AdaPBS top particle (== round 7 HIST ens010), run 1500 -> 2025,
                 B(Y) = 900 dV / mean(A(Y), A(Y+1)) as in wgms_compare.py
                 (adapbs/out_region_v8_a5v10/).
- fixed_static:  MultipleFlowlineMassBalance on the inversion flowlines (RGI-date geometry)
                 with the static calibration of the L3 (adapbs_static_* in the gdir). This is
                 the standard OGGM calibration: it matches Hugonnet on that geometry.
- fixed_adapbs:  the same fixed geometry with the transient's melt_f and prcp_fac, and
                 temp_bias re-tuned so that the 2000-2019 mean == Hugonnet. Same MB
                 sensitivity as the transient run: isolates the effect of the geometry.
Parameters are passed to the MB model explicitly; nothing is written to the gdirs.

OGGM hydrological years (hydro_month_nh = 10): model year Y = Oct Y-1 .. Sep Y = WGMS year.
Statistics on each glacier's common years (WGMS <= 2024): mean bias, linear trend (per
decade), std of the detrended series and its ratio, r of the detrended series, bias by
period. "long" = records starting <= 1970 with >= 40 years.

    cd adapbs
    PYTHONPATH=../lia_geometry/oggm_adapbs:../lia_geometry $LOCAL_PY wgms_fixed_geom.py
-> wgms_fixed_geom_a5v10/{series.csv, stats.csv, params.csv, summary.csv, *.png}
"""
import os
import warnings

import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
TAG = 'region_v8_a5v10'
OUT = os.path.join(HERE, 'wgms_fixed_geom_a5v10')
os.makedirs(OUT, exist_ok=True)
WD = os.environ.get('LAB_WD') or os.path.join(HERE, '_wd_wgms_fixed')
RHO = 900.
YMAX = 2024
MIN_N = 15
IDS = [l.strip() for l in open(os.path.join(HERE, 'wgms_ids.txt')) if l.strip()]
SRC = ['transient', 'fixed_static', 'fixed_adapbs']
COL = dict(WGMS='k', transient='C0', fixed_static='C3', fixed_adapbs='C1')
LAB = dict(WGMS='WGMS', transient='transient (round 7 HIST)',
           fixed_static='fixed geometry, static calibration',
           fixed_adapbs='fixed geometry, AdaPBS mf/pf, tb re-tuned')
PERIODS = [(1880, 1979), (1980, 1999), (2000, YMAX)]


def wgms_obs():
    from oggm import utils
    links, d = utils.get_wgms_files()
    out = {}
    for _, r in links.iterrows():
        if r.RGI60_ID in IDS and r.RGI60_ID not in out:
            df = pd.read_csv(os.path.join(d, f'mbdata_WGMS-{int(r.WGMS_ID):05d}.csv'))
            s = df.set_index('YEAR').ANNUAL_BALANCE.dropna()
            out[r.RGI60_ID] = (r.NAME.strip(), s[s.index <= YMAX].astype(float))
    return out


def stats(model, obs):
    yrs = obs.index.intersection(model.dropna().index)
    if len(yrs) < MIN_N:
        return None
    x = np.asarray(yrs, float)
    o, m = obs.loc[yrs].values, model.loc[yrs].values
    po, pm = np.polyfit(x, o, 1), np.polyfit(x, m, 1)
    ro, rm = o - np.polyval(po, x), m - np.polyval(pm, x)
    d = dict(n=len(yrs), y0=int(x.min()), y1=int(x.max()),
             mean_obs=o.mean(), mean_mod=m.mean(), bias=m.mean() - o.mean(),
             rmse=np.sqrt(np.mean((m - o) ** 2)), r=np.corrcoef(o, m)[0, 1],
             trend_obs=po[0] * 10, trend_mod=pm[0] * 10, trend_err=(pm[0] - po[0]) * 10,
             std_obs=ro.std(ddof=1), std_mod=rm.std(ddof=1),
             std_ratio=rm.std(ddof=1) / ro.std(ddof=1), r_detr=np.corrcoef(ro, rm)[0, 1])
    for a, b in PERIODS:
        k = (x >= a) & (x <= b)
        d[f'bias_{a}_{b}'] = (m[k] - o[k]).mean() if k.sum() >= 5 else np.nan
    return d


if __name__ == '__main__':
    import glacier_lab as lab
    from oggm.core.massbalance import MultipleFlowlineMassBalance

    obs = wgms_obs()
    gdirs = lab.setup([i for i in IDS if i in obs], working_dir=WD)
    rows, series, prows = [], [], []
    for gdir in gdirs:
        rid = gdir.rgi_id
        name, o = obs[rid]
        # transient: the AdaPBS top particle
        ds = xr.open_dataset(os.path.join(HERE, f'out_{TAG}', f'{rid}_{TAG}.nc'))
        i = int(np.argmax(np.nan_to_num(ds.weight.values)))
        years = ds.time.values.astype(int)
        vol, area = ds.volume_km3.values[i], ds.area_km2.values[i]
        b = RHO * 1e3 * np.diff(vol) / (0.5 * (area[:-1] + area[1:]))
        mb = {'transient': pd.Series(b, index=years[:-1])}
        p_tr = dict(melt_f=float(ds.melt_f[i]), prcp_fac=float(ds.prcp_fac[i]),
                    temp_bias=float(ds.temp_bias[i]))
        for k, v in p_tr.items():   # the L5 gdir carries the top particle
            assert abs(gdir.settings[k] - v) < 1e-6, (rid, k, gdir.settings[k], v)
        p_st = {k: float(gdir.settings[f'adapbs_static_{k}']) for k in p_tr}

        ref = gdir.observations['ref_mb']
        y0, y1 = [int(s[:4]) for s in ref['period'].split('_')]
        hyrs = np.arange(y0, y1)
        yrs = np.arange(1880, YMAX + 1)

        def fixed(p):
            return MultipleFlowlineMassBalance(gdir, use_inversion_flowlines=True, **p)

        m_st = fixed(p_st)
        hug_st = m_st.get_specific_mb(year=hyrs).mean()
        mb['fixed_static'] = pd.Series(m_st.get_specific_mb(year=yrs), index=yrs)

        def misfit(tb):
            return fixed(dict(p_tr, temp_bias=tb)).get_specific_mb(year=hyrs).mean() - ref['value']
        tb_fx = brentq(misfit, p_tr['temp_bias'] - 4, p_tr['temp_bias'] + 4, xtol=1e-4)
        p_fx = dict(p_tr, temp_bias=tb_fx)
        mb['fixed_adapbs'] = pd.Series(fixed(p_fx).get_specific_mb(year=yrs), index=yrs)
        hug_fx_untuned = misfit(p_tr['temp_bias']) + ref['value']

        prows.append(dict(rgi_id=rid, name=name, rgi_area_km2=gdir.rgi_area_km2,
                          hugonnet=ref['value'], hugonnet_err=ref['err'],
                          transient_dmdtda=float(ds.pred[i, 0]),
                          fixed_static_hug=hug_st, fixed_adapbs_hug_untuned=hug_fx_untuned,
                          **{f'tr_{k}': v for k, v in p_tr.items()},
                          **{f'st_{k}': v for k, v in p_st.items()},
                          fx_temp_bias=tb_fx))
        print(f'{rid} {name[:22]:22s} Hugonnet {ref["value"]:7.1f} | transient '
              f'{float(ds.pred[i, 0]):7.1f} | fixed static {hug_st:7.1f} | fixed AdaPBS '
              f'untuned {hug_fx_untuned:7.1f} -> tb {p_tr["temp_bias"]:+.2f} -> {tb_fx:+.2f}')
        for src in SRC:
            st = stats(mb[src], o)
            if st is None:
                continue
            st.update(source=src, rgi_id=rid, name=name, rgi_area_km2=gdir.rgi_area_km2)
            rows.append(st)
            s = mb[src]
            series.append(pd.DataFrame({'rgi_id': rid, 'source': src,
                                        'year': s.index, 'mb': s.values}))
        series.append(pd.DataFrame({'rgi_id': rid, 'source': 'WGMS', 'year': o.index,
                                    'mb': o.values}))

    S = pd.DataFrame(rows)
    S['long'] = (S.y0 <= 1970) & (S.n >= 40)
    S.to_csv(os.path.join(OUT, 'stats.csv'), index=False)
    Ser = pd.concat(series)
    Ser.to_csv(os.path.join(OUT, 'series.csv'), index=False)
    Pr = pd.DataFrame(prows)
    Pr.to_csv(os.path.join(OUT, 'params.csv'), index=False)

    # ---- summary
    def summarise(g):
        return pd.Series(dict(
            n=len(g), trend_obs_med=g.trend_obs.median(), trend_mod_med=g.trend_mod.median(),
            trend_ratio_med=(g.trend_mod / g.trend_obs).median(),
            trend_err_med=g.trend_err.median(), trend_mae=g.trend_err.abs().mean(),
            trend_r=np.corrcoef(g.trend_obs, g.trend_mod)[0, 1],
            bias_med=g.bias.median(), rmse_med=g.rmse.median(), r_med=g.r.median(),
            std_ratio_med=g.std_ratio.median(), r_detr_med=g.r_detr.median(),
            **{f'bias_{a}_{b}_med': g[f'bias_{a}_{b}'].median() for a, b in PERIODS}))
    common = set.intersection(*[set(g.rgi_id) for _, g in S.groupby('source')])
    C = S[S.rgi_id.isin(common)]
    summ = pd.concat({'all': C.groupby('source').apply(summarise),
                      'long': C[C.long].groupby('source').apply(summarise)})
    # how often is the transient trend closer to WGMS than the fixed geometry one?
    W = C.pivot(index='rgi_id', columns='source', values='trend_err').abs()
    lg = C[C.source == 'transient'].set_index('rgi_id').long
    for sub, ids in [('all', W.index), ('long', lg[lg].index)]:
        for f in ['fixed_static', 'fixed_adapbs']:
            summ.loc[(sub, 'transient'), f'closer_than_{f}'] = \
                (W.loc[ids, 'transient'] < W.loc[ids, f]).mean()
    summ.to_csv(os.path.join(OUT, 'summary.csv'))
    pd.set_option('display.width', 250)
    print(f'\n{len(common)} glaciers, {int(lg.sum())} long records (start <= 1970, >= 40 yr)')
    print(summ.round(2).T.to_string())
    cols = ['name', 'rgi_area_km2', 'n', 'y0', 'y1', 'trend_obs', 'trend_mod', 'bias',
            'bias_1880_1979', 'std_ratio', 'r_detr']
    T = C.pivot(index='rgi_id', columns='source', values='trend_mod')
    T.insert(0, 'trend_obs', C.groupby('rgi_id').trend_obs.first())
    T.insert(0, 'y0', C.groupby('rgi_id').y0.first())
    T.insert(0, 'n', C.groupby('rgi_id').n.first())
    T.insert(0, 'name', C.groupby('rgi_id').name.first().str[:20])
    print('\ntrend per glacier (mm w.e. per decade)')
    print(T.sort_values('y0').round(0).to_string())

    # ---- figures
    Ser = Ser[(Ser.year >= 1950) & (Ser.year <= YMAX)]
    P = Ser.pivot_table(index=['rgi_id', 'year'], columns='source', values='mb')
    P = P.dropna(subset=['WGMS'])
    P = P[P.index.get_level_values(0).isin(common)]
    longids = set(lg[lg].index)

    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    # (a) composite MB, long records, the glaciers observed in each year
    a = ax[0, 0]
    L = P[P.index.get_level_values(0).isin(longids)]
    comp = L.groupby(level='year').mean()
    nn = L.groupby(level='year').size()
    comp = comp[nn >= 8]
    for src in ['WGMS'] + SRC:
        sm = comp[src].rolling(5, center=True, min_periods=3).mean()
        a.plot(comp.index, comp[src], c=COL[src], lw=0.6, alpha=0.4)
        a.plot(sm.index, sm, c=COL[src], lw=2 if src == 'WGMS' else 1.6, label=LAB[src])
    a.axhline(0, c='grey', lw=0.5)
    a.set_ylabel('mm w.e.')
    a.set_title(f'(a) mean annual MB, {len(longids)} long records (glaciers observed '
                'that year; 5-yr mean bold)', fontsize=9, loc='left')
    a.legend(fontsize=8)
    # (b) bias model - WGMS by 5-yr block, all glacier-years
    a = ax[0, 1]
    D = P[SRC].sub(P['WGMS'], axis=0)
    blk = (D.index.get_level_values('year') // 5) * 5 + 2.5
    g = D.groupby(blk)
    mu, se, cnt = g.mean(), g.std() / np.sqrt(g.size().values[:, None]), g.size()
    ok = cnt >= 20
    for src in SRC:
        a.errorbar(mu.index[ok], mu[src][ok], yerr=se[src][ok], c=COL[src], marker='o',
                   ms=4, capsize=2, label=LAB[src])
    a.axhline(0, c='k', lw=0.8)
    a.axvspan(2000, 2020, color='grey', alpha=0.15, lw=0)
    a.text(2001, a.get_ylim()[1] * 0.9, 'calibration\n(Hugonnet)', fontsize=7)
    a.set_ylabel('model - WGMS (mm w.e.)')
    a.set_title('(b) bias by 5-yr block, all glacier-years (mean +- s.e.)', fontsize=9,
                loc='left')
    # (c) trend scatter
    a = ax[1, 0]
    for src in SRC:
        gg = C[C.source == src]
        a.scatter(gg.trend_obs, gg.trend_mod, c=COL[src], s=np.where(gg.long, 40, 12),
                  alpha=0.8, label=LAB[src])
    lo, hi = -900, 200
    a.plot([lo, hi], [lo, hi], 'k-', lw=0.8)
    a.set_xlim(lo, hi); a.set_ylim(lo, hi)
    a.set_xlabel('WGMS trend (mm w.e. per decade)'); a.set_ylabel('model trend')
    a.set_title('(c) trend over each record (large: long records)', fontsize=9, loc='left')
    # (d) boxplots of trend error, long vs all
    a = ax[1, 1]
    data, pos, cc = [], [], []
    for j, (sub, ids) in enumerate([('all', common), ('long', longids)]):
        for k, src in enumerate(SRC):
            data.append(C[(C.source == src) & C.rgi_id.isin(ids)].trend_err.values)
            pos.append(j * 4 + k)
            cc.append(COL[src])
    bp = a.boxplot(data, positions=pos, widths=0.7, patch_artist=True, showfliers=True)
    for pa, c in zip(bp['boxes'], cc):
        pa.set_facecolor(c); pa.set_alpha(0.6)
    a.axhline(0, c='k', lw=0.8)
    a.set_xticks([1, 5])
    a.set_xticklabels([f'all ({len(common)})', f'long records ({len(longids)})'])
    a.set_ylabel('trend model - WGMS (mm w.e. per decade)')
    a.set_title('(d) trend error', fontsize=9, loc='left')
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'wgms_fixed_geom.png'), dpi=150)

    # per-glacier cumulative MB (observed years only), long records
    show = (C[(C.source == 'transient') & C.long].sort_values('n', ascending=False)
            .rgi_id.values[:9])
    fig, axs = plt.subplots(3, 3, figsize=(14, 10))
    for a, rid in zip(axs.flat, show):
        g = P.loc[rid]
        for src in ['WGMS'] + SRC:
            a.plot(g.index, g[src].cumsum() * 1e-3, c=COL[src], lw=2 if src == 'WGMS' else 1.3,
                   label=LAB[src])
        st = C[C.rgi_id == rid].set_index('source')
        a.set_title(f'{st.name.iloc[0]} | trend obs {st.trend_obs.iloc[0]:.0f}, tr '
                    f'{st.trend_mod["transient"]:.0f}, fx {st.trend_mod["fixed_static"]:.0f}',
                    fontsize=8, loc='left')
        a.set_ylabel('cum. MB (m w.e.)')
    axs.flat[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'wgms_fixed_geom_glaciers.png'), dpi=130)
    print('figures in', OUT)

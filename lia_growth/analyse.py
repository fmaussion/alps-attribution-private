"""Tables from the growth runs (out/runs/*.pkl).

Per outline x MB kind x config (group sums over the member glaciers):
- rV_anch / rV_henz: volume when the group first reaches the LIA outline area, over the
  anchored target (OGGM RGI-date volume + Henz LIA - today) / over the Henz volume;
- rA_anch / rA_henz: area when the group first reaches that volume, over the outline area;
- at the area match: AAR at the Henz ELA (vs Henz's hypsometry), mean surface elevation
  minus Henz's, share of the area beyond the RGI-date terminus, lowest ice surface minus
  Henz's; the control (lin: ELA, minus Henz's ELA; cmb: dT);
- lin only: area / volume ratios when the ELA passes Henz's ELA (like for like with IGM).

    $LOCAL_PY analyse.py > out/analyse.txt   -> out/metrics.csv, out/summary.csv
"""
import os
import glob
import pickle

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 40)
pd.set_option('display.max_rows', 400)
ZB = np.arange(500, 5001, 50.)
HOLD = 100
SIZE = [0, 0.5, 2, 10, 1000]


def first_cross(x, y, target):
    """Interpolated index value where y first reaches target (y increasing), or nan."""
    y = np.asarray(y)
    k = np.where(y >= target)[0]
    if len(k) == 0 or k[0] == 0:
        return np.nan
    k = k[0]
    return x[k - 1] + (x[k] - x[k - 1]) * (target - y[k - 1]) / (y[k] - y[k - 1])


def at(df, t, col):
    return np.interp(t, df.index.values, df[col].values)


def snap_sum(o, t):
    """Group area / volume per elevation bin at the snapshot nearest to t."""
    a = v = 0.
    for df, sn in o.values():
        ts = np.array(sorted(sn['binned']))
        k = ts[np.argmin(np.abs(ts - t))]
        a = a + sn['binned'][k][0]
        v = v + sn['binned'][k][1]
    return a, v


def metrics(lid, res, to, henz_hyps):
    rows = []
    hz_z, hz_a = henz_hyps[lid]
    aar_hz = hz_a[hz_z >= to.ela_henz].sum() / hz_a.sum()
    zmean_hz = np.average(hz_z, weights=hz_a)
    for key, o in res.items():
        if key == 'meta' or not isinstance(key, tuple):
            continue
        kind, cfg = key
        dfs = [x[0] for x in o.values()]
        if not dfs:       # no glacier with a model flowline (outline 1158)
            continue
        n = min(len(d) for d in dfs)
        g = sum(d.iloc[:n][['volume_km3', 'area_km2', 'a_valley_km2']] for d in dfs)
        g['ctrl'] = dfs[0].ctrl.iloc[:n]
        # the biggest member (RGI area) for the terminus
        big = max(o, key=lambda r: o[r][0].area_km2.iloc[0])
        g['zmin_sfc'] = o[big][0].zmin_sfc.iloc[:n]
        t = g.index.values.astype(float)
        r = dict(LIA_ID=lid, kind=kind, config=cfg, stop=res['meta'].get(key),
                 n_years=n, A0=g.area_km2.iloc[0], V0=g.volume_km3.iloc[0])
        # anchored target on the run's own start volume (vol_fac configs start elsewhere)
        v_anch = r['V0'] + (to.V_henz - to.V_henz_today)
        r['V_anch_run'] = v_anch
        # the run's own adjusted present-day state: end of the hold at the balance control
        # (a forward-only glen_a change thickens / thins the glacier there)
        r['V_hold'] = g.volume_km3.loc[HOLD] if HOLD in g.index else np.nan
        dv_hz = to.V_henz - to.V_henz_today
        tA = first_cross(t, g.area_km2, to.A_obs)
        r['tA'] = tA
        if np.isfinite(tA):
            vA = at(g, tA, 'volume_km3')
            gb = at(g, tA, 'a_valley_km2')
            # terminus on the RGI-date surface (== the valley floor downstream), as
            # lia_geometry/terminus_analysis.py does with the obs on today's DEM
            sn0 = o[big][1]['full'][0]['surface_h']
            k = int(np.clip(round(at(o[big][0], tA, 'length_m') / DXM[big]) - 1, 0,
                            len(sn0) - 1))
            r.update(V_atA=vA, rV_anch=vA / v_anch, rV_henz=vA / to.V_henz,
                     rdV_hold=(vA - r['V_hold']) / dv_hz,
                     valley_frac=gb / to.A_obs, gain_below=gb,
                     gain_above=to.A_obs - gb - r['A0'], z_term_rgi=float(sn0[k]),
                     dzmin=at(g, tA, 'zmin_sfc') - to.zmin_henz,
                     ctrl_atA=at(g, tA, 'ctrl'))
            a_z, _ = snap_sum(o, tA)
            zc = ZB + 25
            r.update(aar_hz=a_z[zc >= to.ela_henz].sum() / a_z.sum(),
                     dzmean=np.average(zc, weights=a_z) - zmean_hz)
        for nm, tv in (('anch', v_anch), ('henz', to.V_henz)):
            tV = first_cross(t, g.volume_km3, tv)
            r[f'rA_{nm}'] = at(g, tV, 'area_km2') / to.A_obs if np.isfinite(tV) else np.nan
        if kind == 'lin':
            # the control decreases: first time it passes the Henz ELA
            te = first_cross(t, -g.ctrl.values, -to.ela_henz)
            if g.ctrl.iloc[0] <= to.ela_henz:
                te = 0.
            if np.isfinite(te):
                r.update(rA_ela=at(g, te, 'area_km2') / to.A_obs,
                         rV_ela=at(g, te, 'volume_km3') / to.V_henz)
            if np.isfinite(tA):
                r['dela_atA'] = r['ctrl_atA'] - to.ela_henz
        r.update(aar_henz=aar_hz)
        rows.append(r)
    return rows


def dx_meters(ids):
    """Flowline grid spacing (m) of each glacier (from the gdirs)."""
    import sys
    sys.path.insert(0, f'{HERE}/../lia_geometry')
    import glacier_lab as lab
    from oggm import GlacierDirectory
    lab.setup([], working_dir=os.environ.get('LAB_WD') or '/tmp/claude-10006/growth_wd')
    out = {}
    for r in ids:
        g = GlacierDirectory(r)
        if g.has_file('model_flowlines'):
            out[r] = g.read_store('model_flowlines')[-1].dx_meter
    return out


DXM = {}

if __name__ == '__main__':
    to = pd.read_csv(f'{HERE}/out/targets_outlines.csv').set_index('LIA_ID')
    DXM.update(dx_meters(pd.read_csv(f'{HERE}/out/targets_rgi.csv').RGIId))
    # observed terminus / gain split (lia_geometry/terminus_analysis.py, today's DEM)
    tg = pd.read_csv(f'{HERE}/../lia_geometry/out/terminus_groups.csv').set_index('LIA_ID')
    to = to.join(tg[['obs_zmin_lia', 'obs_zmin_rgi', 'obs_gain_below', 'obs_gain_above']])
    with open(f'{HERE}/out/henz_hyps.pkl', 'rb') as f:
        hyps = pickle.load(f)
    rows = []
    for fp in sorted(glob.glob(f'{HERE}/out/runs/*.pkl')):
        lid = int(os.path.basename(fp)[:-4])
        with open(fp, 'rb') as f:
            res = pickle.load(f)
        rows += metrics(lid, res, to.loc[lid], hyps)
    m = pd.DataFrame(rows).merge(to[['set', 'A_obs', 'V_henz', 'V_anch', 'A_rgi', 'n_rgi',
                                     'obs_zmin_lia', 'obs_gain_below', 'obs_gain_above']],
                                 left_on='LIA_ID', right_index=True)
    m['dz_term'] = m.z_term_rgi - m.obs_zmin_lia
    m['below_share'] = m.gain_below / (m.gain_below + m.gain_above)
    m['obs_below_share'] = m.obs_gain_below / (m.obs_gain_below + m.obs_gain_above)
    # common subset: outlines where every config of the kind reaches the outline area
    nc = m.groupby('kind').config.nunique()
    okc = m.loc[m.rV_anch.notna()].groupby(['kind', 'LIA_ID']).config.nunique()
    m['common'] = [okc.get((k, l), 0) == nc[k] for k, l in zip(m.kind, m.LIA_ID)]
    m['size'] = pd.cut(m.A_obs, SIZE)
    m.to_csv(f'{HERE}/out/metrics.csv', index=False)
    print(f'{m.LIA_ID.nunique()} outlines, stop reasons:', m.stop.value_counts().to_dict())

    def summ(d):
        dc = d.loc[d.common]
        return pd.Series(dict(
            n_reach=d.V_atA.notna().sum(), n_common=len(dc),
            rV_anch=dc.rV_anch.median(), rV_henz=dc.rV_henz.median(),
            rdV_hold=dc.rdV_hold.median(), vhold=(dc.V_hold / dc.V0).median(),
            # sums over the common outlines (dominated by the big ones)
            sV_anch=dc.V_atA.sum() / dc.V_anch_run.sum(),
            sV_henz=dc.V_atA.sum() / dc.V_henz.sum(),
            rA_anch=dc.rA_anch.median(), rA_henz=dc.rA_henz.median(),
            aar=dc.aar_hz.median(), aar_henz=dc.aar_henz.median(),
            dzmean=dc.dzmean.median(),
            below=dc.below_share.median(), below_obs=dc.obs_below_share.median(),
            dz_term=dc.dz_term.median(),
            dela=dc.dela_atA.median(), rA_ela=dc.rA_ela.median(), rV_ela=dc.rV_ela.median()))

    s = m.groupby(['kind', 'config'])[list(m.columns)].apply(summ)
    s.to_csv(f'{HERE}/out/summary.csv')
    print('\n=== medians over the common outlines (every config reaches the outline area) ===')
    print('rV: volume at the outline area / target; sV: sums; rA: area at the target volume / '
          'outline area; aar: AAR at the Henz ELA (Henz: aar_henz); dzmean: mean surface - '
          'Henz (m); below: share of the area gain beyond the RGI terminus (obs: below the RGI '
          'zmin); dz_term: terminus (RGI-date surface) - obs LIA zmin (m); lin: dela = ELA at '
          'the area match - Henz ELA, rA_ela / rV_ela at the Henz ELA; rdV_hold: (V at the outline '
          'area - V at the end of the hold) / Henz (LIA - today); vhold: V end of hold / V0')
    print(s.round(3).to_string())
    mc = m.loc[m.common]
    for kind in m.kind.unique():
        d = mc.loc[mc.kind == kind]
        print(f'\n=== {kind}: rV_anch (volume at the outline area / anchored target), '
              'median by size class (km2), common outlines ===')
        t = d.pivot_table(index='config', columns='size', values='rV_anch', aggfunc='median',
                          observed=True)
        t.columns = [f'{c} n={(d.loc[d.config == "ref", "size"] == c).sum()}' for c in t.columns]
        print(t.round(2).to_string())
        print(f'--- {kind}: rA_anch (area at the anchored volume / outline area) ---')
        print(d.pivot_table(index='config', columns='size', values='rA_anch',
                            aggfunc='median', observed=True).round(2).to_string())
        print(f'--- {kind}: dz_term (m) and gain share beyond the RGI terminus, by size ---')
        print(d.pivot_table(index='config', columns='size', values='dz_term',
                            aggfunc='median', observed=True).round(0).to_string())
        print(d.pivot_table(index='config', columns='size', values='below_share',
                            aggfunc='median', observed=True).round(2).to_string())
        print('obs below share by size:', d.loc[d.config == 'ref'].groupby(
            'size', observed=True).obs_below_share.median().round(2).to_dict())
        print(f'--- {kind}: single-glacier outlines vs test18 groups, rV_anch ---')
        print(d.pivot_table(index='config', columns='set', values='rV_anch',
                            aggfunc='median').round(2).to_string())

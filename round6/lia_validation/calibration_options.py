"""Step 3: should we calibrate glacier by glacier to the LIA state?

1. Independent check: Leclercq length records (17 Alpine glaciers with
   pre-1850 data). Retreat from the LIA maximum (obs: max over 1840-1875,
   model: max over 1800-1875) to the last observation (1978-2010), against
   the LIA area mismatch of the glacier's outline. Bossons is
   RGI60-11.03646 (OGGM's link file and leclercq_alps/ say 03648, which is
   Bionnassay).
2. Can the pre-1850 climate (192 members) explain the mismatch? Per outline,
   the member closest to the obs LIA area.
3. Attribution under each calibration option, emulated in the round 6
   conditional set-up (state ens178, 2025, glaciers/attribution.py
   definitions). A calibration to the LIA state is emulated as a change of
   the 1850 volume only, scaled around the 2015 volume as the Reinthaler
   emulation (V1850' = V2015 + k (V1850 - V2015)); the anthropogenic loss A
   is kept, because it does not depend on the 1850 state (r = 0.999 between
   states). k per outline group from the LIA target:
     area-based   V_target = V_LIA,mod (A_obs / A_mod)^1.375 (volume-area scaling)
     volume-based V_target = V_obs (Reinthaler's own bed)
     k = (V_target - V2015) / (V_LIA,mod - V2015), clipped to [0.2, 5].
   Options: none; uniform k (one for the region, from the outlines; plus
   the regional Reinthaler dV emulation, k = 1.13); k per reg_ID
   (subregional); k per LIA size class; k per outline (per glacier). Glaciers outside the groups
   (remnant outlines, no outline) get the uniform k.
   This leaves out what a parameter recalibration would also change: the
   glacier's sensitivity, hence A itself (not testable without new runs).
4. Emergence: per-glacier detection years of state ens010 vs ens178.

    python calibration_options.py    # ~1 min
-> calib_options_<WIN>.csv, leclercq_lia_<WIN>.csv, figs/lia_calibration_<WIN>.png
"""
import glob
import os

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

import validate as V

HERE = V.HERE
ROOT = V.ROOT
GL = f'{ROOT}/round6/glaciers'
NAME = 'perm_pf3.5_mf5_lam12'
STATE = 'ens178'
GAMMA = 1.375
K_CLIP = (0.2, 5.)
MIN_LOSS = 0.1
LEC = f'{ROOT}/climate_analysis/leclercq_alps/leclercq_alps_pre1850.csv'
BOSSONS_FIX = {'RGI60-11.03648': 'RGI60-11.03646'}
ENS = f'{ROOT}/round5/output_ens/ens_pf3.5_mf5_lam12'


def leclercq(po, g):
    obs = pd.read_csv(LEC)
    obs['rgi_id'] = obs.rgi_id.replace(BOSSONS_FIX)
    ids = obs.rgi_id.unique()
    files = sorted(glob.glob(f'{ENS}/lmr_mira_hist_ens*_reg11.nc'))
    L = {}
    for f in files:
        with xr.open_dataset(f) as ds:
            x = ds.length.sel(rgi_id=ids, time=slice(1800, 2010)).load()
        x['time'] = x.time.astype(int)
        L[f.split('_')[-2]] = x.to_pandas()           # time x rgi
    rows = []
    for (name, rid), d in obs.groupby(['name', 'rgi_id']):
        d = d.sort_values('year')
        end = d[d.year <= 2010].iloc[-1]
        r = {'name': name, 'rgi_id': rid, 'region': d.region.iloc[0], 'end_year': int(end.year),
             'dL_obs_m': end.dL_rel}
        mods = {}
        for m, x in L.items():
            mods[m] = x.loc[int(end.year), rid] - x.loc[1800:1875, rid].max()
        mods = pd.Series(mods)
        r['dL_mod_ens010_m'] = mods['ens010']
        r['dL_mod_ens178_m'] = mods['ens178']
        r['dL_mod_p05_m'], r['dL_mod_p95_m'] = mods.quantile(0.05), mods.quantile(0.95)
        r['ln_ratio_dL'] = np.log(r['dL_mod_ens010_m'] / r['dL_obs_m'])
        grp = g.get(rid, np.nan)
        r['group_LIA_ID'] = grp
        if grp in po.index:
            r['obs_lia_area'] = po.loc[grp, 'obs_area']
            r['mod_lia_area_ens010'] = po.loc[grp, 'mod_area_ref']
            r['lr_area_ens010'] = po.loc[grp, 'lr_area_ref']
        rows.append(r)
    return pd.DataFrame(rows).set_index('name')


def options(po, M, g, st):
    att = pd.read_csv(f'{GL}/figs/glaciers_attribution_{NAME}_state178_ref2025.csv', index_col=0)
    ids = att.index
    with xr.open_dataset(f'{GL}/cube_{NAME}_state178.nc') as c:
        hv = c.hist_volume.sel(time=[2015, 2025]).load().to_pandas().T   # km3 (the unit attr is stale)
    V2015, V2025 = hv[2015].reindex(ids), hv[2025].reindex(ids)
    V1850 = att.V1850
    chk = np.abs(V1850 - M['vol_1850'].loc[STATE].reindex(ids)).max()
    chk2 = np.abs(V2025 - att.V_hist_2025).max()
    print(f'checks: |V1850 cube - round5| max {chk:.2e} km3, |V2025| max {chk2:.2e}')
    A = att.anthro_loss_median

    gg = g.reindex(ids)                                   # glacier -> group (NaN outside)
    v15_grp = V2015.groupby(gg).sum().reindex(po.index).fillna(0)
    vmod = po.mod_vol_alt
    targets = {'area-based': vmod * (po.obs_area / po.mod_area_alt) ** GAMMA,
               'volume-based': po.obs_vol}
    res, kk = [], {}

    def summarise(lab, target, k_g):
        k_g = k_g.reindex(ids)
        v1850 = V2015 + k_g * (V1850 - V2015)
        L = v1850 - V2025
        valid = L > MIN_LOSS * v1850
        sh = (A / L)[valid]
        res.append({'option': lab, 'target': target,
                    'regional V1850 (km3)': v1850.sum(),
                    'regional share (sum A / sum L)': A.sum() / L.sum(),
                    'median share': sh.median(), 'P16': sh.quantile(0.16), 'P84': sh.quantile(0.84),
                    'n valid': int(valid.sum()),
                    'Spearman(share, RGI area)': spearmanr(sh, att.rgi_area_km2[valid]).correlation,
                    'k median': k_g.median(), 'k P16': k_g.quantile(0.16), 'k P84': k_g.quantile(0.84)})
        kk[(lab, target)] = (A / L).where(valid)

    summarise('none (model state)', '-', pd.Series(1.0, index=ids))
    kr = 180. / (att.V1850.sum() - V2015.sum())
    summarise('uniform, Reinthaler dV 180 km3', '-', pd.Series(kr, index=ids))
    clipped = {}
    for tname, vt in targets.items():
        num, den = vt - v15_grp, vmod - v15_grp
        k_u = num.sum() / den.sum()
        k_reg = num.groupby(po.reg_ID).sum() / den.groupby(po.reg_ID).sum()
        k_grp = (num / den).clip(*K_CLIP)
        clipped[tname] = float(((num / den) < K_CLIP[0]).mean() + ((num / den) > K_CLIP[1]).mean())
        fill = pd.Series(k_u, index=ids)
        summarise('uniform, from the outlines', tname, pd.Series(k_u, index=ids))
        summarise('per subregion (reg_ID)', tname, gg.map(po.reg_ID).map(k_reg).fillna(fill))
        sc = V.size_class(po.obs_area)
        k_sc = num.groupby(sc, observed=False).sum() / den.groupby(sc, observed=False).sum()
        summarise('per LIA size class', tname, gg.map(sc).map(k_sc).astype(float).fillna(fill))
        summarise('per outline', tname, gg.map(k_grp).fillna(fill))
    R = pd.DataFrame(res)
    return R, kk, clipped, att


def toe_states():
    d = {s: pd.read_csv(f'{GL}/figs/glaciers_detection_{NAME}_state{s}_w15.csv', index_col=0)
         for s in ['010', '178']}
    a, b = d['010']['volume_toe_2'], d['178']['volume_toe_2'].reindex(d['010'].index)
    both = a.notnull() & b.notnull()
    return {'n_both_detected': int(both.sum()), 'n_010': int(a.notnull().sum()), 'n_178': int(b.notnull().sum()),
            'identical': float((a[both] == b[both]).mean()),
            'within_2yr': float(((a[both] - b[both]).abs() <= 2).mean()),
            'median_abs_diff': float((a[both] - b[both]).abs().median()),
            'regional_median_010': float(a.median()), 'regional_median_178': float(b.median())}


def best_member(po, mg):
    """Per outline, the member whose LIA area is closest to the obs."""
    lr = np.log(mg['area'] / po.obs_area)              # member x group
    best = lr.abs().min()
    return {'median |lr| ens010': float(po.lr_area_ref.abs().median()),
            'median |lr| best member': float(best.median()),
            'sd lr ens010': float(po.lr_area_ref.std()),
            'rms lr best member': float(np.sqrt((lr.abs().min() ** 2).mean()))}


def figure(lec, R, kk):
    fig, axs = plt.subplots(1, 3, figsize=(16, 6.2))
    ax = axs[0]
    o = lec.sort_values('dL_obs_m')
    y = np.arange(len(o))
    ax.barh(y + 0.2, -o.dL_obs_m / 1000, height=0.38, color=V.C_OBS, label='Leclercq (obs)')
    ax.barh(y - 0.2, -o.dL_mod_ens010_m / 1000, height=0.38, color=V.C_REF, label='OGGM ens010')
    ax.errorbar(-o.dL_mod_ens010_m / 1000, y - 0.2,
                xerr=[((o.dL_mod_p95_m - o.dL_mod_ens010_m) / 1000).clip(lower=0),
                      ((o.dL_mod_ens010_m - o.dL_mod_p05_m) / 1000).clip(lower=0)],
                fmt='none', ecolor=V.C_ENS, lw=1.5)
    ax.set_yticks(y, [f'{n} ({int(e)})' for n, e in zip(o.index, o.end_year)])
    ax.set_xlabel('retreat since the LIA maximum (km)')
    ax.set_title('(a) Length change, LIA max -> last obs', loc='left', fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc='upper right')
    ax.grid(axis='y', visible=False)
    ax = axs[1]
    ok = lec.lr_area_ens010.notnull()
    ax.scatter(lec.lr_area_ens010[ok], lec.ln_ratio_dL[ok], s=30, color=V.C_REF, edgecolor='white')
    for n, r in lec[ok].iterrows():
        ax.annotate(n, (r.lr_area_ens010, r.ln_ratio_dL), xytext=(4, 2), textcoords='offset points',
                    fontsize=7, color=V.INK2)
    ax.axhline(0, color=V.INK, lw=0.8); ax.axvline(0, color=V.INK, lw=0.8)
    r = np.corrcoef(lec.lr_area_ens010[ok], lec.ln_ratio_dL[ok])[0, 1]
    ax.set_xlabel('ln(model / obs), LIA area of the outline')
    ax.set_ylabel('ln(model / obs), retreat since the LIA max')
    ax.set_title(f'(b) Length vs outline mismatch, ens010 (r = {r:.2f})', loc='left', fontsize=10)
    ax = axs[2]
    sel = [('none (model state)', '-', V.INK2, '-'),
           ('uniform, Reinthaler dV 180 km3', '-', V.INK2, '--'),
           ('per subregion (reg_ID)', 'area-based', V.C_ALT, '-'),
           ('per outline', 'area-based', V.C_REF, '-'),
           ('per outline', 'volume-based', V.C_REF, ':')]
    for lab, t, col, ls in sel:
        x = kk[(lab, t)].dropna()
        reg = R.loc[(R.option == lab) & (R.target == t), 'regional share (sum A / sum L)'].iloc[0]
        V.ecdf(ax, x.clip(0, 1.5) * 100, color=col, ls=ls, lw=1.8,
               label=f'{lab}{"" if t == "-" else ", " + t}: median {x.median():.0%}, regional {reg:.0%}')
    ax.set_xlabel('anthropogenic share 1850-2025, per glacier (%, clip 150)')
    ax.set_ylabel('cumulative fraction of glaciers')
    ax.set_title(f'(c) Share under each LIA calibration option ({STATE})', loc='left', fontsize=10)
    ax.legend(frameon=False, fontsize=7, loc='upper left', bbox_to_anchor=(0, -0.14))
    fig.tight_layout()
    fig.savefig(f'{V.FIGS}/lia_calibration_{V.WIN}.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    s, links, without, st, M, filled, yamax = V.load()
    g, main, main_status, nb = V.groups(s, links)
    po, mg, fr = V.per_outline(s, links, st, M, filled, g, nb)

    lec = leclercq(po, g)
    lec.to_csv(f'{HERE}/leclercq_lia_{V.WIN}.csv')
    print(lec.round(2).to_string())
    ok = lec.lr_area_ens010.notnull()
    print(f'r(lr_area, ln dL ratio) = {np.corrcoef(lec.lr_area_ens010[ok], lec.ln_ratio_dL[ok])[0, 1]:.2f} '
          f'(n={ok.sum()}); median model/obs retreat {np.exp(lec.ln_ratio_dL.median()):.2f}; '
          f'median lr_area of these outlines {lec.lr_area_ens010.median():+.2f}')

    print(best_member(po, mg))
    print(toe_states())

    R, kk, clipped, att = options(po, M, g, st)
    R.to_csv(f'{HERE}/calib_options_{V.WIN}.csv', index=False)
    print(R.round(3).to_string())
    print('k clipped (fraction of groups):', clipped)
    figure(lec, R, kk)

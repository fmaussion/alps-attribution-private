"""Analyse the Alps-wide forcing experiments of lf_regional.py.

Per experiment (exp = member + pre-1850 temperature perturbation, no recalibration):
- LIA area / volume: sum of per-glacier max area_min_h over 1800-1875 (volume in the
  year of the max), on the glaciers present in every experiment. Outline-corrected as an
  offset on round 7: corrected(exp) = round 7 ens010 corrected
  (round7/figs/lia_max_corrected_<R7>.csv, validate.py additive correction) +
  [raw(exp) - raw(base010)]. Also with the remnant glaciers removed explicitly.
- ΔV LIA -> 2015 (model + the not-modelled outline volume 9.9 km3, as validate.py)
  against Reinthaler 180 ± 39.
- present day: area 2003 (time 2004), area change 2003 -> 2015, mass change 2000-2020
  (900 kg m-3 x ΔV / RGI area) against the base run;
- Leclercq: median length change 1860-1920 / 1920-1970 / 1970-2000 and the retreat
  ratio (LIA max -> last obs), as member_lengths.py;
- single-glacier outlines > 1 km2 (single_ids.txt): LIA / RGI area, obs 1.78;
- terminus lowering LIA - RGI date per LIA outline group (outlines > 1 km2), from the
  length and the flowline of out/geometry_*.pkl (RGI-date surface as vertical
  reference, as terminus_analysis.py VERT=rgi), against the outlines.

    $LOCAL_PY lf_analyse.py [tag]          (tag default v1: regional/<tag>/chunk*.nc)
-> regional/<tag>/summary.csv, figs/lf_<tag>.png
"""
import glob
import os
import pickle
import sys

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
INV = f'{ROOT}/data/inventories'
TAG = sys.argv[1] if len(sys.argv) > 1 else 'v1'
R7 = 'ens_v8_adapbs_a5v10'
LEC = f'{ROOT}/climate_analysis/leclercq_alps/leclercq_alps_pre1850.csv'
P = [(1860, 1920), (1920, 1970), (1970, 2000)]
NOT_MOD_A, NOT_MOD_V = 410.3, 9.88
RT_DV, RT_DV_ERR = 180., 39.
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e1e0d9'
plt.rcParams.update({'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID,
                     'grid.linewidth': 0.6, 'axes.axisbelow': True, 'font.size': 9,
                     'axes.spines.top': False, 'axes.spines.right': False})


def load():
    files = sorted(glob.glob(f'{HERE}/regional/{TAG}/chunk*.nc'))
    first = xr.open_dataset(files[0])
    ds = xr.concat([xr.open_dataset(f)[['area_min_h', 'volume', 'length', 'error']]
                    for f in files], dim='rgi_id')
    ds['member'] = first.member
    ds['tpert'] = first.tpert
    print(f'{len(files)} chunks, {ds.sizes["rgi_id"]} glaciers, {ds.sizes["exp"]} exps')
    ok = np.isfinite(ds.area_min_h.isel(time=-1)).all(dim='exp').drop_vars('time').values
    print(f'{int((~ok).sum())} glaciers with a failed run in some exp: dropped')
    return ds.isel(rgi_id=ok).load()


def lia(ds):
    w = ds.sel(time=slice(1800, 1875))
    imax = w.area_min_h.fillna(-1).argmax(dim='time')
    a = w.area_min_h.isel(time=imax)
    v = w.volume.isel(time=imax)
    L = w.length.isel(time=imax)
    return a, v, L, w.time.values[imax.values]


def main():
    ds = load()
    a_lia, v_lia, L_lia, _ = lia(ds)
    s = pd.read_csv(f'{INV}/lia_outlines_summary.csv', index_col=0)
    links = pd.read_csv(f'{INV}/lia_rgi6_links.csv')
    main_ = links.loc[links.is_main_lia]
    remnant = set(main_.loc[main_.LIA_ID.map(s.status) == 'remnant', 'RGIId'])
    is_rem = xr.DataArray([r in remnant for r in ds.rgi_id.values], dims='rgi_id',
                          coords={'rgi_id': ds.rgi_id})
    r7 = pd.read_csv(f'{ROOT}/round7/figs/lia_max_corrected_{R7}.csv')
    r7 = r7.loc[r7.member == 'ens010'].iloc[0]
    out = pd.DataFrame(index=ds.exp.values)
    out['member'] = ds.member.values
    out['tpert'] = ds.tpert.values
    out['A_lia_raw'] = a_lia.sum('rgi_id').values
    out['V_lia_raw'] = v_lia.sum('rgi_id').values
    out['A_lia_corr'] = r7.area_corr + out.A_lia_raw - out.loc['base010', 'A_lia_raw']
    out['V_lia_corr'] = r7.vol_corr + out.V_lia_raw - out.loc['base010', 'V_lia_raw']
    out['A_lia_direct'] = (a_lia.where(~is_rem, 0).sum('rgi_id').values + NOT_MOD_A)
    out['V_lia_direct'] = (v_lia.where(~is_rem, 0).sum('rgi_id').values + NOT_MOD_V)
    v15 = ds.volume.sel(time=2016).sum('rgi_id').values
    out['dV_lia_2015'] = out.V_lia_direct - v15
    a03 = ds.area_min_h.sel(time=2004).sum('rgi_id').values
    out['A_2003'] = a03
    out['dA_0315'] = ds.area_min_h.sel(time=2016).sum('rgi_id').values / a03 - 1
    out['dV_0020'] = (ds.volume.sel(time=2020) - ds.volume.sel(time=2000)).sum('rgi_id').values
    # Leclercq
    lec = pd.read_csv(LEC)
    lec['rgi_id'] = lec.rgi_id.replace({'RGI60-11.03648': 'RGI60-11.03646'})
    rows = []
    for rid, o in lec.groupby('rgi_id'):
        if rid not in ds.rgi_id.values:
            continue
        o = o.sort_values('year')
        full = o.year.min() <= 1860 and o.year.max() >= 2000
        end = o[o.year <= 2010].iloc[-1]
        Lg = ds.length.sel(rgi_id=rid).to_pandas()          # exp x time
        r = {'rgi_id': rid, 'full': full,
             'ret_obs': float(end.dL_rel),
             **{f'obs_{a}': np.interp(b, o.year, o.dL) - np.interp(a, o.year, o.dL)
                for a, b in P}}
        for e in ds.exp.values:
            x = Lg.loc[e]
            r[f'{e}|ret'] = x.loc[int(end.year)] - x.loc[1800:1875].max()
            for a, b in P:
                r[f'{e}|{a}'] = x.loc[b] - x.loc[a]
        rows.append(r)
    lc = pd.DataFrame(rows)
    for e in ds.exp.values:
        out.loc[e, 'ret_ratio'] = (lc[f'{e}|ret'] / lc.ret_obs).median()
        for a, b in P:
            out.loc[e, f'dL_{a}_{b}'] = lc.loc[lc.full, f'{e}|{a}'].median()
    obs_row = {f'dL_{a}_{b}': lc.loc[lc.full, f'obs_{a}'].median() for a, b in P}
    # single-glacier outlines
    single = [l.strip() for l in open(f'{HERE}/single_ids.txt') if l.strip()]
    single = [r for r in single if r in ds.rgi_id.values]
    term = pd.read_csv(f'{HERE}/out/terminus_groups.csv', index_col=0)
    t1 = term.set_index('main_rgi').loc[single]
    a_rgi = ds.area_min_h.sel(time=2004, rgi_id=single).sum('rgi_id').values
    out['single_ratio'] = a_lia.sel(rgi_id=single).sum('rgi_id').values / a_rgi
    single_obs = t1.obs_A_lia.sum() / t1.obs_A_rgi.sum()
    # terminus lowering per group from length
    geo = {}
    for f in sorted(glob.glob(f'{HERE}/out/geometry_*.pkl')):
        with open(f, 'rb') as fh:
            for r in pickle.load(fh):
                geo[r['rgi_id']] = (r['dx'], r['rgi']['surface_h'])
    main2 = main_.loc[main_.LIA_ID.map(s.status) == 'modelled']
    big = term.loc[term.obs_A_lia > 1]
    L04 = ds.length.sel(time=2004)
    dz = {e: [] for e in ds.exp.values}
    obs_dz, sizes = [], []
    for lid, g in big.iterrows():
        ids = [i for i in main2.loc[main2.LIA_ID == lid, 'RGIId'] if i in geo and
               i in ds.rgi_id.values]
        if not ids:
            continue
        obs_dz.append(g.obs_dz)
        sizes.append(g.obs_A_lia)

        def zmin(Lsel):
            zz = []
            for i in ids:
                dx, z = geo[i]
                n = int(round(float(Lsel.sel(rgi_id=i)) / dx))
                if n > 0:
                    zz.append(z[min(n, len(z)) - 1])
            return min(zz) if zz else np.nan
        z0 = zmin(L04.isel(exp=0))
        for k, e in enumerate(ds.exp.values):
            dz[e].append(zmin(L_lia.isel(exp=k)) - zmin(L04.isel(exp=k)))
    obs_dz, sizes = np.array(obs_dz), np.array(sizes)
    for e in ds.exp.values:
        d = np.array(dz[e])
        out.loc[e, 'dz_med_gt1'] = np.nanmedian(d)
        out.loc[e, 'dz_med_gt5'] = np.nanmedian(d[sizes > 5])
    obs_row.update(dz_med_gt1=np.median(obs_dz), dz_med_gt5=np.median(obs_dz[sizes > 5]),
                   single_ratio=single_obs, A_lia_corr=4248, V_lia_corr=285,
                   dV_lia_2015=-RT_DV, ret_ratio=1.)
    out.loc['OBS'] = pd.Series(obs_row)
    out.to_csv(f'{HERE}/regional/{TAG}/summary.csv')
    return out


def plot(out):
    d = out.drop('OBS')
    lf = d.loc[d.index.str.startswith('lf010')]
    dt = {}
    for e in lf.index:
        tp = pd.read_csv(f'{HERE}/forcing/{lf.loc[e, "tpert"]}.csv', index_col=0).iloc[:, 0]
        dt[e] = tp.loc[1750:1849].mean()
    lf = lf.assign(dT=pd.Series(dt))
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
    obs = out.loc['OBS']
    for ax, col, lab, ref in [(axs[0], 'A_lia_corr', 'LIA area, outline-corrected (km²)',
                               (4248, 217)),
                              (axs[1], 'dL_1860_1920', 'length change 1860–1920 (m), '
                                                      'Leclercq median', (obs.dL_1860_1920, 0)),
                              (axs[2], 'single_ratio', 'LIA / RGI area, single-glacier '
                                                       'outlines > 1 km²',
                               (obs.single_ratio, 0))]:
        ax.scatter(lf.dT, lf[col], color='#86b6ef', s=25, label='ens010 + LMR MC anomaly')
        for e, mk, c in [('base010', 'o', '#2a78d6'), ('base118', 's', '#eb6834')]:
            ax.scatter(0, d.loc[e, col], marker=mk, color=c, s=50, label=e, zorder=3)
        for e in d.index[d.index.str.contains('cool')]:
            dT = -float(e[-2:]) / 10
            c = '#2a78d6' if '010' in e else '#eb6834'
            ax.scatter(dT, d.loc[e, col], marker='v', color=c, s=40, zorder=3)
        ax.axhline(ref[0], color=INK, lw=0.8, ls='--')
        if ref[1]:
            ax.axhspan(ref[0] - ref[1], ref[0] + ref[1], color=GRID, alpha=0.6)
        ax.set_xlabel('pre-1850 perturbation, mean 1750–1849 (K)')
        ax.set_ylabel(lab)
    axs[0].legend(frameon=False, fontsize=8)
    axs[0].set_title('triangles: blanket cooling; dashed: obs', loc='left', fontsize=9)
    fig.tight_layout()
    fig.savefig(f'{HERE}/figs/lf_{TAG}.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    out = main()
    pd.set_option('display.width', 250, 'display.max_columns', 30)
    cols = ['A_lia_corr', 'V_lia_corr', 'A_lia_direct', 'dV_lia_2015', 'A_2003', 'dA_0315',
            'dV_0020', 'ret_ratio', 'dL_1860_1920', 'dL_1920_1970', 'dL_1970_2000',
            'single_ratio', 'dz_med_gt1', 'dz_med_gt5']
    print(out[cols].round(3))
    plot(out)

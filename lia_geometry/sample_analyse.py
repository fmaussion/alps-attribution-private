"""Analyse forward/<tag>/fwd_*.nc (sample_forward.py): configs x forcing variants on the
370-glacier sample (357 single-RGI-glacier outlines > 1 km2 + the 18 test glaciers).

Per config x variant (top particle calibrated on ens010; config a5v10 = round 7):
- single-glacier outlines (glacier == outline, obs from out/terminus_groups.csv):
  ΣA_LIA / ΣA_RGI (obs 1.78), median ln(A_LIA mod / obs), median LIA terminus minus the
  outline's DEM minimum, median terminus lowering LIA - RGI vs obs;
- present day on the whole sample: ΣA(2003) / ΣA_RGI, mass change 2000-2020
  (900 x ΔV / ΣA_RGI) vs Hugonnet (Σ obs, from the calibration files);
- Leclercq (the 15 records spanning 1860-2000): median length change per period,
  retreat ratio.

    $LOCAL_PY sample_analyse.py [tag]
-> forward/<tag>/summary.csv
"""
import glob
import os
import pickle
import sys

import numpy as np
import pandas as pd
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
TAG = sys.argv[1] if len(sys.argv) > 1 else 's1'
LEC = f'{ROOT}/climate_analysis/leclercq_alps/leclercq_alps_pre1850.csv'
P = [(1860, 1920), (1920, 1970), (1970, 2000)]


def main():
    files = sorted(glob.glob(f'{HERE}/forward/{TAG}/fwd_*.nc'))
    ds = xr.concat([xr.open_dataset(f) for f in files], dim='rgi_id').load()
    ids = list(ds.rgi_id.values)
    print(f'{len(files)} files, {len(ids)} glaciers, configs {list(ds.config.values)}')
    term = pd.read_csv(f'{HERE}/out/terminus_groups.csv', index_col=0).set_index('main_rgi')
    single = [l.strip() for l in open(f'{HERE}/single_ids.txt') if l.strip()]
    single = [r for r in single if r in ids]
    t1 = term.loc[single]
    geo = {}
    for f in sorted(glob.glob(f'{HERE}/out/geometry_*.pkl')):
        with open(f, 'rb') as fh:
            for r in pickle.load(fh):
                if r['rgi_id'] in ids:
                    geo[r['rgi_id']] = (r['dx'], r['rgi']['surface_h'])
    # obs targets (dmdtda, area, volume) from a calibration file of each glacier
    obs = {}
    for rid in ids:
        f = f'{HERE}/calib/{rid}_s_ad02l4.nc'
        if os.path.exists(f):
            with xr.open_dataset(f) as c:
                obs[rid] = c.obs.values
    obs = pd.DataFrame(obs, index=['dmdtda', 'area', 'vol']).T
    lec = pd.read_csv(LEC)
    lec['rgi_id'] = lec.rgi_id.replace({'RGI60-11.03648': 'RGI60-11.03646'})

    def zterm(rid, L):
        dx, z = geo[rid]
        n = int(round(float(L) / dx))
        return z[min(n, len(z)) - 1] if n > 0 else np.nan

    rows = []
    for c in ds.config.values:
        for v in ds.variant.values:
            d = ds.sel(config=c, variant=v)
            ok = np.isfinite(d.area_min_h.sel(time=2004)).values
            dd = d.isel(rgi_id=ok)
            w = dd.sel(time=slice(1800, 1875))
            imax = w.area_min_h.fillna(-1).argmax('time')
            a_lia = w.area_min_h.isel(time=imax).to_pandas()
            l_lia = w.length.isel(time=imax).to_pandas()
            a04 = dd.area_min_h.sel(time=2004).to_pandas()
            l04 = dd.length.sel(time=2004).to_pandas()
            s = [r for r in single if r in a_lia.index]
            r = dict(config=c, variant=v, n=int(ok.sum()), n_single=len(s))
            r['single_ratio'] = a_lia[s].sum() / a04[s].sum()
            r['single_obs_ratio'] = t1.loc[s, 'obs_A_lia'].sum() / t1.loc[s, 'obs_A_rgi'].sum()
            r['single_lnA_med'] = np.median(np.log(a_lia[s] / t1.loc[s, 'obs_A_lia']))
            r['single_A_lia_sum'] = a_lia[s].sum()
            r['single_A_lia_obs'] = t1.loc[s, 'obs_A_lia'].sum()
            zl = pd.Series({i: zterm(i, l_lia[i]) for i in s if i in geo})
            z0 = pd.Series({i: zterm(i, l04[i]) for i in s if i in geo})
            r['zlia_err_med'] = (zl - t1.loc[zl.index, 'obs_zmin_lia']).median()
            r['dz_med'] = (zl - z0).median()
            r['dz_obs_med'] = t1.loc[zl.index, 'obs_dz'].median()
            big = [i for i in zl.index if t1.loc[i, 'obs_A_lia'] > 5]
            r['dz_med_gt5'] = (zl - z0)[big].median()
            r['dz_obs_med_gt5'] = t1.loc[big, 'obs_dz'].median()
            o = obs.loc[[i for i in a04.index if i in obs.index]]
            r['A2003_ratio'] = a04[o.index].sum() / o.area.sum()
            dv = (dd.volume.sel(time=2020) - dd.volume.sel(time=2000)).to_pandas()[o.index]
            r['dmdtda_mod'] = dv.sum() * 1e9 * 900 / (o.area.sum() * 1e6) / 20
            r['dmdtda_obs'] = (o.dmdtda * o.area).sum() / o.area.sum()
            # Leclercq
            lr = []
            for rid, lo in lec.groupby('rgi_id'):
                if rid not in a_lia.index:
                    continue
                lo = lo.sort_values('year')
                end = lo[lo.year <= 2010].iloc[-1]
                x = dd.length.sel(rgi_id=rid).to_pandas()
                q = dict(ratio=(x.loc[int(end.year)] - x.loc[1800:1875].max()) / end.dL_rel)
                if lo.year.min() <= 1860 and lo.year.max() >= 2000:
                    for a, b in P:
                        q[f'{a}'] = x.loc[b] - x.loc[a]
                lr.append(q)
            lr = pd.DataFrame(lr)
            r['ret_ratio'] = lr.ratio.median()
            for a, b in P:
                r[f'dL_{a}_{b}'] = lr[f'{a}'].median()
            rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(f'{HERE}/forward/{TAG}/summary.csv', index=False)
    return out


if __name__ == '__main__':
    out = main()
    pd.set_option('display.width', 250, 'display.max_columns', 30)
    cols = ['config', 'variant', 'n', 'single_ratio', 'single_obs_ratio', 'single_lnA_med',
            'zlia_err_med', 'dz_med_gt5', 'dz_obs_med_gt5', 'A2003_ratio', 'dmdtda_mod',
            'dmdtda_obs', 'ret_ratio', 'dL_1860_1920', 'dL_1920_1970', 'dL_1970_2000']
    print(out[cols].round(3).to_string(index=False))

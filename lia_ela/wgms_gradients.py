"""OGGM MB profiles and gradients vs WGMS, every Alpine glacier with >= 10 profile years.

WGMS band profiles from the OGGM sample data (wgms/mb_profiles, mm w.e. -> m ice),
years <= 2020 with >= 4 bands. RGI 11-02 (Pyrenees) excluded. OGGM: the a5v10 top particle
(L5 state tree gdirs, MonthlyTIModel, climate_historical = ens010; all members are the same
series after 1850), evaluated on the same bands and years.

Gradients (m ice / m), per year and per glacier:
- ablation: linear fit over the bands in [ELA_obs - 500, ELA_obs] (ELA_obs = the obs zero
  crossing, or the top band if the whole profile is negative), same bands for OGGM;
- accumulation: the same over [ELA_obs, ELA_obs + 500];
- >= 3 bands needed. Glacier value = median over the years.
Mean profiles: bands present in >= 80% of the years (50% if < 4 bands), years that
have all of them.

    PYTHONPATH=../lia_geometry/oggm_adapbs:../lia_geometry $LOCAL_PY wgms_gradients.py
-> out/wgms_grad_years.csv, out/wgms_grad_glaciers.csv, out/wgms_mean_profiles.pkl
"""
import os
import pickle
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
WGMS = ('/home/users/fmaussion/.oggm/oggm-sample-data-ae1dfa73a34bd31ba977945056d5ad34b58060ef'
        '/wgms')
RHO, SEC, WIN, MIN_YEARS, YMAX = 900., 365.25 * 86400, 500., 10, 2020
Z = np.arange(1000, 4800, 10.)


def zero_cross(z, b):
    i = np.where(np.diff(np.sign(b)) > 0)[0]
    if len(i) == 0:
        return np.nan
    i = i[0]
    return z[i] + (z[i + 1] - z[i]) * (-b[i]) / (b[i + 1] - b[i])


def fit(z, b, lo, hi):
    ok = (z >= lo) & (z <= hi) & np.isfinite(b)
    return np.polyfit(z[ok], b[ok], 1)[0] if ok.sum() >= 3 else np.nan


def gradients(z, bo, bm):
    eo = zero_cross(z, bo)
    e = eo if np.isfinite(eo) else (z.max() + 1 if np.all(bo < 0) else z.min() - 1)
    return dict(ela_obs=eo, ela_mod_bands=zero_cross(z, bm),
                gabl_obs=fit(z, bo, e - WIN, e), gabl_mod=fit(z, bm, e - WIN, e),
                gacc_obs=fit(z, bo, e, e + WIN), gacc_mod=fit(z, bm, e, e + WIN))


def wgms_list():
    from oggm import utils
    links, _ = utils.get_wgms_files()
    l = links.loc[links.RGI60_ID.str.startswith('RGI60-11')]
    out = []
    for _, r in l.iterrows():
        f = f'{WGMS}/mb_profiles/profile_WGMS-{int(r.WGMS_ID):05d}.csv'
        if not os.path.exists(f):
            continue
        df = pd.read_csv(f, index_col=0).dropna(how='all')
        df.columns = df.columns.astype(float)
        df = df.loc[(df.notna().sum(axis=1) >= 4) & (df.index <= YMAX)] / RHO   # m ice
        if len(df) >= MIN_YEARS:
            out.append((r.RGI60_ID, r.NAME.strip(), df))
    return out


if __name__ == '__main__':
    import glacier_lab as lab
    from oggm.core.massbalance import MonthlyTIModel
    wd = os.environ.get('LAB_WD') or '/tmp/claude-10006/ela_henz_wd'
    lab.setup([], working_dir=wd)
    import geopandas as gpd
    from oggm import utils
    rgi = gpd.read_file(utils.get_rgi_region_file('11', version='62')).set_index('RGIId')
    gl = [x for x in wgms_list() if rgi.loc[x[0], 'O2Region'] != '2']   # no 11-02
    gdirs = {g.rgi_id: g for g in lab.setup([r for r, _, _ in gl], working_dir=wd)}
    yrows, grows, prof = [], [], {}
    for rid, name, df in gl:
        gd = gdirs[rid]
        mb = MonthlyTIModel(gd, filename='climate_historical')
        for y, row in df.iterrows():
            row = row.dropna()
            z, bo = row.index.values, row.values
            bm = mb.get_annual_mb(z, year=int(y)) * SEC
            yrows.append(dict(rgi_id=rid, name=name, year=int(y), n_bands=len(z),
                              b_obs=bo.mean(), b_mod=bm.mean(),
                              ela_mod=zero_cross(Z, mb.get_annual_mb(Z, year=int(y)) * SEC),
                              **gradients(z, bo, bm)))
        # mean profile on the bands present in >= 80% of the years
        cov = df.notna().mean()
        bands = cov.index[cov >= 0.8].values
        if len(bands) < 4:      # band sets that change a lot over time (Stubacher Sonnblick)
            bands = cov.index[cov >= 0.5].values
        yrs = df.index[df[bands].notna().all(axis=1)]
        bo = df.loc[yrs, bands].mean().values
        bm = np.mean([mb.get_annual_mb(bands, year=int(y)) for y in yrs], axis=0) * SEC
        prof[rid] = dict(name=name, z=bands, bo=bo, bm=bm, years=(yrs.min(), yrs.max(), len(yrs)),
                         bo_std=df.loc[yrs, bands].std().values)
        yy = pd.DataFrame([r for r in yrows if r['rgi_id'] == rid])
        gm = gradients(bands, bo, bm)
        grows.append(dict(rgi_id=rid, name=name, area=gd.rgi_area_km2, n_years=len(yy),
                          y0=yy.year.min(), y1=yy.year.max(),
                          melt_f=mb.melt_f, prcp_fac=mb.prcp_fac, temp_bias=mb.temp_bias,
                          b_obs=yy.b_obs.mean(), b_mod=yy.b_mod.mean(),
                          ela_obs=yy.ela_obs.median(), ela_mod=yy.ela_mod.median(),
                          n_abl=yy.gabl_obs.notna().sum(), n_acc=yy.gacc_obs.notna().sum(),
                          gabl_obs=yy.gabl_obs.median(), gabl_mod=yy.gabl_mod.median(),
                          gacc_obs=yy.gacc_obs.median(), gacc_mod=yy.gacc_mod.median(),
                          **{f'{k}_meanprof': v for k, v in gm.items()}))
        print(rid, name, len(yy), flush=True)
    pd.DataFrame(yrows).to_csv(f'{HERE}/out/wgms_grad_years.csv', index=False)
    g = pd.DataFrame(grows)
    g.to_csv(f'{HERE}/out/wgms_grad_glaciers.csv', index=False)
    with open(f'{HERE}/out/wgms_mean_profiles.pkl', 'wb') as f:
        pickle.dump(prof, f)
    print('done', len(g))

"""OGGM ELAs at the LIA vs Henz et al. (2025), and present-day ELAs / MB gradients vs WGMS.

Henz et al. 2025 (TC 19, 5913; data/LIA_IGM_thicknesses) give a *steady-state* ELA per
LIA outline: IGM run with a linear MB profile (0.005 / 0.009 m ice per m above / below
the ELA, accumulation capped at 2 m ice) and a very slow ELA lowering, read when the
glacier reaches its mapped LIA length. That ELA is the balanced-budget ELA (ELA0) of
their LIA geometry under their MB profile.

Per glacier (the RGI glaciers whose main LIA outline is the same, summed):
- henz_ela: their ELA (CSV).
- ELA0 = the ELA of the MB profile that gives zero glacier-wide balance on a hypsometry.
  Two profiles x two geometries:
    profile 'henz' : their linear profile, shifted in height;
    profile 'oggm' : the OGGM MB model (a5v10 particle, gdir settings) with the mean
                     climate of LIA_CLIM of a member, shifted by a temperature bias dT;
    geometry 'henz': surface elevations of their LIA reconstruction inside the outline
                     (their surface + thickness rasters);
    geometry 'oggm': the round 7 state-tree geometry in the year of max area 1850-1875
                     of a state member (lia_geometry/out/geometry_*.pkl), summed over the
                     group's RGI glaciers.
  For the 'oggm' profile, dT is the warming (> 0) or cooling (< 0) that puts that
  geometry in balance: dT < 0 means the climate of LIA_CLIM was too warm for it.
- The OGGM climatic ELA (mean annual MB = 0 on a height grid) by period, members 010 and
  118. Same method as lia_geometry/ela_check.py.
- WGMS (OGGM sample data mb_profiles, present day): yearly ELA (zero crossing of the
  band profile) and the ablation gradient (linear fit of b(z) below the ELA), and the
  same for OGGM ens010 on the same years and bands.

    PYTHONPATH=../lia_geometry/oggm_adapbs:../lia_geometry $LOCAL_PY ela_henz.py [nproc]
-> out/ela_henz.csv (one row per glacier x member), out/wgms_ela.csv, out/profiles.pkl
"""
import os
import sys
import glob
import pickle
import warnings
import multiprocessing as mp

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio import features, windows
from scipy.optimize import brentq

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
sys.path.insert(0, f'{ROOT}/lia_geometry')

HZ = f'{ROOT}/data/LIA_IGM_thicknesses'
HZ_CSV = f'{HZ}/Alps-wide_glacier_geometry_50m_resolution_henz_et_al_2025.csv'
HZ_SFC = f'{HZ}/Alps-wide_LIA_surface_elevation_with_glaciers_henz_et_al_2025.tif'
HZ_THK = f'{HZ}/Alps-wide_LIA_glacier_thickness_henz_et_al_2025.tif'
LIA_SHP = f'{ROOT}/data/LIA_glacier_outlines_Alps/LIA_Alps_Reinthaler_Paul_2024.shp'
LINKS = f'{ROOT}/data/inventories/lia_rgi6_links.csv'
GEOM = f'{ROOT}/lia_geometry/out/geometry_{{}}.pkl'
WGMS = ('/home/users/fmaussion/.oggm/oggm-sample-data-ae1dfa73a34bd31ba977945056d5ad34b58060ef'
        '/wgms')
OUT = f'{HERE}/out'

Z = np.arange(1000, 4800, 10.)
LIA_CLIM = (1800, 1849)       # climate the LIA glaciers grew in (the max is 1850-1875)
PERIODS = {'1800_1849': (1800, 1849), '1850_1875': (1850, 1875),
           '1971_1990': (1971, 1990), '2000_2019': (2000, 2019)}
MEMBERS = [10, 118]           # climate members (010 = calibration member)
GEOM_STATES = {10: 'ens083', 118: 'ens118'}   # LIA geometry used with each member
# ens010 is not a state member; ens083 is the median 1850-volume state (closest to it)
SEC = 365.25 * 86400
RHO = 900.

HENZ_ACC, HENZ_ABL, HENZ_CAP = 0.005, 0.009, 2.0   # m ice / m, m ice


def henz_b(z, ela):
    d = z - ela
    return np.where(d > 0, np.minimum(HENZ_ACC * d, HENZ_CAP), HENZ_ABL * d)


def ela0_henz(z, a):
    f = lambda e: np.sum(a * henz_b(z, e))
    return brentq(f, 500, 5500)


def zero_cross(z, b):
    """Lowest crossing from negative to positive MB (linear interpolation)."""
    s = np.sign(b)
    i = np.where(np.diff(s) > 0)[0]
    if len(i) == 0:
        return np.nan
    i = i[0]
    return z[i] + (z[i + 1] - z[i]) * (-b[i]) / (b[i + 1] - b[i])


def hyps_henz(lia_id, lia_geom):
    """Henz LIA surface elevations inside the outline where thk > 0 (50 m cells).

    The two rasters are on the same 50 m lattice (different extents)."""
    arrs = []
    for f in (HZ_SFC, HZ_THK):
        with rasterio.open(f) as s:
            w = windows.from_bounds(*lia_geom.bounds, transform=s.transform)
            w = w.round_offsets().round_lengths()
            arrs.append(s.read(1, window=w).astype(float))
            tr = s.window_transform(w)
    sfc, thk = arrs
    m = features.rasterize([(lia_geom, 1)], out_shape=sfc.shape, transform=tr,
                           fill=0).astype(bool)
    ok = m & np.isfinite(sfc) & (thk > 0)
    info = dict(henz_area_raster=ok.sum() * 2500 / 1e6,
                henz_vol_raster=float(np.sum(np.where(m, thk, 0)) * 2500 / 1e9))
    return sfc[ok], np.full(ok.sum(), 2500.), info


class Profile:
    """Mean annual MB (m ice / yr) of an OGGM MB model over a period, with a dT shift."""

    def __init__(self, mb, years):
        self.mb, self.years, self.tb0 = mb, years, mb.temp_bias

    def __call__(self, z, dt=0.):
        self.mb.temp_bias = self.tb0 + dt
        try:
            b = np.mean([self.mb.get_annual_mb(z, year=y) for y in self.years], axis=0)
        finally:
            self.mb.temp_bias = self.tb0
        return b * SEC

    def ela0(self, z, a):
        """dT that balances the hypsometry (z, a), and the ELA of that profile."""
        # bin the hypsometry to 10 m to keep it cheap
        zb = np.round(z / 10.) * 10.
        dfh = pd.Series(a).groupby(zb).sum()
        zz, aa = dfh.index.values.astype(float), dfh.values
        f = lambda dt: np.sum(aa * self(zz, dt))
        dt = brentq(f, -6, 6, xtol=0.005)
        return dt, zero_cross(Z, self(Z, dt))


GWIN = 500.   # ablation gradient: fit over the GWIN m below the ELA


def ablation_gradient(z, b, ela):
    """Linear fit of b(z) over [ELA - GWIN, ELA] (m ice / m), NaN if < 3 points."""
    ok = np.isfinite(b) & (z < ela) & (z >= ela - GWIN)
    if ok.sum() < 3:
        return np.nan
    return np.polyfit(z[ok], b[ok], 1)[0]


def wgms_profiles(rgi_id):
    from oggm import utils
    links, _ = utils.get_wgms_files()
    l = links.loc[links.RGI60_ID == rgi_id]
    for _, r in l.iterrows():
        f = f'{WGMS}/mb_profiles/profile_WGMS-{int(r.WGMS_ID):05d}.csv'
        if os.path.exists(f):
            df = pd.read_csv(f, index_col=0).dropna(how='all')
            df.columns = df.columns.astype(float)
            return r.NAME.strip(), df / 1000. * 1000. / RHO   # mm w.e. -> m ice
    return None, None


def one(args):
    rid, group, lia_id, wd = args
    import glacier_lab as lab
    from oggm import GlacierDirectory
    from oggm.core.massbalance import MonthlyTIModel
    lab.setup([], working_dir=wd)
    hz = pd.read_csv(HZ_CSV).set_index('LIA_ID')
    lia = gpd.read_file(LIA_SHP).set_index('LIA_ID')
    rows, prof_out, wrows = [], {}, []

    # geometries
    zh, ah, info = hyps_henz(lia_id, lia.loc[lia_id, 'geometry'])
    geo, vol = {}, {}
    for g in group:
        with open(GEOM.format(g[-5:-2]), 'rb') as f:
            rec = {r['rgi_id']: r for r in pickle.load(f)}.get(g)
        if rec is None:
            continue
        for k in set(GEOM_STATES.values()) | {'rgi'}:
            kk = k if k == 'rgi' else f'{k}_liamax'
            if kk not in rec:
                continue
            st = rec[kk]
            ok = st['area'] > 0
            z0, a0 = geo.get(k, (np.array([]), np.array([])))
            geo[k] = (np.r_[z0, st['surface_h'][ok]], np.r_[a0, st['area'][ok]])
            vol[k] = vol.get(k, 0.) + float(np.sum(st['area'][ok] * st['thick'][ok])) / 1e9
    he = hz.loc[lia_id]
    base = dict(rgi_id=rid, lia_id=lia_id, n_rgi=len(group), henz_ela=he.ela,
                henz_area=he.Area_LIA, henz_vol=he.volume, henz_aabr=he.AABR_alps,
                henz_aar=he.AAR, henz_thar=he.THAR, **info,
                henz_zmin=zh.min(), henz_zmax=zh.max(),
                ela0_henzprof_henzgeom=ela0_henz(zh, ah))
    for k, (zg, ag) in geo.items():
        base[f'area_{k}'] = ag.sum() / 1e6
        base[f'zmin_{k}'] = zg.min()
        base[f'ela0_henzprof_{k}'] = ela0_henz(zg, ag)
        base[f'vol_{k}'] = vol[k]
        base[f'zmean_{k}'] = np.average(zg, weights=ag)
        base[f'aar_{k}'] = ag[zg > he.ela].sum() / ag.sum()   # at the Henz ELA
    base['zmean_henz'] = np.average(zh, weights=ah)
    base['aar_henz'] = ah[zh > he.ela].sum() / ah.sum()

    gdir = GlacierDirectory(rid)
    for m in MEMBERS:
        cis = '' if m == 10 else f'_hist_ens{m:03d}'
        mb = MonthlyTIModel(gdir, filename='climate_historical', input_filesuffix=cis)
        r = dict(base, member=m, melt_f=mb.melt_f, prcp_fac=mb.prcp_fac,
                 temp_bias=mb.temp_bias)
        # climatic ELAs per period
        for p, (a, b) in PERIODS.items():
            pr = Profile(mb, range(a, b + 1))
            bz = pr(Z)
            r[f'ela_{p}'] = zero_cross(Z, bz)
            r[f'gabl_{p}'] = ablation_gradient(Z, bz, r[f'ela_{p}']) if np.isfinite(
                r[f'ela_{p}']) else np.nan
            prof_out[(rid, m, p)] = bz
        # balanced-budget ELAs with the LIA climate
        pr = Profile(mb, range(LIA_CLIM[0], LIA_CLIM[1] + 1))
        r['dT_henzgeom'], r['ela0_oggmprof_henzgeom'] = pr.ela0(zh, ah)
        st = GEOM_STATES[m]
        r['geom_state'] = st
        for k in [st, 'rgi']:
            if k in geo:
                key = 'oggmgeom' if k == st else 'rgigeom'
                r[f'dT_{key}'], r[f'ela0_oggmprof_{key}'] = pr.ela0(*geo[k])
        rows.append(r)

    # WGMS: present-day ELA and ablation gradient, obs vs ens010
    name, wp = wgms_profiles(rid)
    if wp is not None:
        mb = MonthlyTIModel(gdir, filename='climate_historical')
        for y, row in wp.iterrows():
            row = row.dropna()
            if len(row) < 4 or y > 2020:
                continue
            zo, bo = row.index.values, row.values
            eo = zero_cross(zo, bo)
            bm = mb.get_annual_mb(zo, year=int(y)) * SEC
            em = zero_cross(Z, mb.get_annual_mb(Z, year=int(y)) * SEC)
            wrows.append(dict(rgi_id=rid, name=name, year=int(y), n_bands=len(zo),
                              zlo=zo.min(), zhi=zo.max(),
                              ela_obs=eo, ela_mod=em,
                              b_mean_obs=bo.mean(), b_mean_mod=bm.mean(),
                              gabl_obs=ablation_gradient(zo, bo, eo if np.isfinite(eo)
                                                         else zo.max() + 1),
                              gabl_mod=ablation_gradient(zo, bm, eo if np.isfinite(eo)
                                                         else zo.max() + 1)))
    print(rid, 'done', flush=True)
    return rows, prof_out, wrows


def groups(ids):
    links = pd.read_csv(LINKS)
    main = links.loc[links.is_main_lia]
    out = []
    for rid in ids:
        lid = main.loc[main.RGIId == rid, 'LIA_ID']
        if len(lid) == 0:
            print(rid, 'no main LIA outline')
            continue
        lid = int(lid.iloc[0])
        out.append((rid, sorted(main.loc[main.LIA_ID == lid, 'RGIId']), lid))
    return out


if __name__ == '__main__':
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    ids = [l.split('#')[0].strip() for l in open(f'{HERE}/ids.txt')]
    ids = [i for i in ids if i]
    import glacier_lab as lab
    wd = os.environ.get('LAB_WD') or '/tmp/claude-10006/ela_henz_wd'
    gr = groups(ids)
    ok = []
    for rid, g, lid in gr:
        try:
            lab.setup([rid], working_dir=wd)
            ok.append((rid, g, lid, wd))
        except Exception as e:
            print(rid, e)
    with mp.get_context('spawn').Pool(nproc) as pool:
        res = pool.map(one, ok)
    os.makedirs(OUT, exist_ok=True)
    df = pd.DataFrame([r for rr in res for r in rr[0]])
    df.to_csv(f'{OUT}/ela_henz.csv', index=False)
    pd.DataFrame([r for rr in res for r in rr[2]]).to_csv(f'{OUT}/wgms_ela.csv',
                                                         index=False)
    prof = {}
    for rr in res:
        prof.update(rr[1])
    with open(f'{OUT}/profiles.pkl', 'wb') as f:
        pickle.dump(dict(Z=Z, prof=prof), f)
    print('done', len(df))

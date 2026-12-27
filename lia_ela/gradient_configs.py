"""MB ablation gradient vs WGMS profiles: AdaPBS particles and MB lever configs.

The question (notes/lia_ELA.md): OGGM's ablation gradient is too flat vs WGMS and vs
Henz et al. (0.009 m ice / m). Which parameters / MB options steepen it, and does any
of them still fit the present-day targets?

Part A, `wgms`: every particle of the AdaPBS runs on the 32 WGMS glaciers
  (adapbs/out_wgms_v8_pf35, v8 gdirs, prior around the static calibration) ->
  per particle: melt_f, prcp_fac, temp_bias, weight, z-scores of the 3 targets, and
  - gabl_wgms: model ablation gradient on the WGMS bands and years (median of the
    yearly fits over the 500 m below the observed ELA), and the obs one;
  - dela_wgms: model - obs ELA (median of years, capped at the top band);
  - gabl_lia / gabl_pd: gradient of the mean 1800-1849 / 2000-2019 profile on a height
    grid (500 m below that profile's ELA), and those ELAs.
Part B, `levers`: the lia_geometry calibrations of the 18 test glaciers
  (lia_geometry/calib/<RGI>_<tag>.nc) for the MB levers ref / tg50 / tg80 / pg05 / pg10 /
  snow / wide: the same numbers for the top N particles by weight.

    PYTHONPATH=../lia_geometry/oggm_adapbs:../lia_geometry $LOCAL_PY gradient_configs.py wgms|levers [nproc]
-> out/grad_wgms_particles.csv, out/grad_lever_particles.csv
"""
import os
import sys
import glob
import ast
import warnings
import multiprocessing as mp

import numpy as np
import pandas as pd
import xarray as xr

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
sys.path.insert(0, f'{ROOT}/lia_geometry')
sys.path.insert(0, HERE)

WGMS_RUN = f'{ROOT}/adapbs/out_wgms_v8_pf35'
CALIB = f'{ROOT}/lia_geometry/calib'
TAGS = ['ref', 'tg50', 'tg80', 'pg05', 'pg10', 'snow', 'wide']
NTOP = 20                         # particles per lever config (by weight)
Z = np.arange(1200, 4500, 20.)
GWIN = 500.
SEC = 365.25 * 86400
RHO = 900.


def zero_cross(z, b):
    s = np.sign(b)
    i = np.where(np.diff(s) > 0)[0]
    if len(i) == 0:
        return np.nan
    i = i[0]
    return z[i] + (z[i + 1] - z[i]) * (-b[i]) / (b[i + 1] - b[i])


def gabl(z, b, ela):
    ok = np.isfinite(b) & (z < ela) & (z >= ela - GWIN)
    if ok.sum() < 3:
        return np.nan
    return np.polyfit(z[ok], b[ok], 1)[0]


def wgms_profile(rid):
    from oggm import utils
    from ela_henz import WGMS
    links, _ = utils.get_wgms_files()
    for _, r in links.loc[links.RGI60_ID == rid].iterrows():
        f = f'{WGMS}/mb_profiles/profile_WGMS-{int(r.WGMS_ID):05d}.csv'
        if os.path.exists(f):
            df = pd.read_csv(f, index_col=0).dropna(how='all')
            df.columns = df.columns.astype(float)
            df = df.loc[df.index <= 2020] / RHO     # mm w.e. -> m ice
            return r.NAME.strip(), df
    return None, None


class MB:
    """Annual MB (m ice / yr) on any heights for one parameter set and MB option."""

    def __init__(self, gdir, p, levers):
        import glacier_lab as lab
        from oggm.core.massbalance import MonthlyTIModel
        from oggm.core.flowline import RectangularBedFlowline
        self.snow = bool(levers.get('snow'))
        kw = dict(filename='climate_historical', check_calib_params=False, **p)
        if self.snow:
            self.lab, self.gdir, self.kw = lab, gdir, kw
            self.RBF = RectangularBedFlowline
            return
        cls = MonthlyTIModel
        if levers.get('pgrad'):
            lab.PGradTIModel.pgrad = float(levers['pgrad'])
            lab.PGradTIModel.z_ref = lab.z_mean(gdir)
            cls = lab.PGradTIModel
        self.m = cls(gdir, **kw)
        if levers.get('temp_grad'):
            self.m.grad = self.m.grad * 0 + float(levers['temp_grad'])

    def series(self, z, years):
        """{year: annual MB on z}. The snow model runs the years in sequence."""
        if self.snow:
            fl = self.RBF(surface_h=np.asarray(z, float), bed_h=np.asarray(z, float) - 50,
                          widths=np.ones(len(z)), map_dx=50, dx=1)
            m = self.lab.SnowTIModel(self.gdir, fl=fl, **self.kw)
            out = {}
            for y in range(min(years) - 5, max(years) + 1):   # 5 extra years to age
                b = m.get_annual_mb(np.asarray(z, float), year=y) * SEC
                if y in years:
                    out[y] = b
            return out
        return {y: self.m.get_annual_mb(np.asarray(z, float), year=y) * SEC for y in years}


def diag(gdir, p, levers, wp):
    """Gradients / ELAs of one parameter set (see the module docstring)."""
    mb = MB(gdir, p, levers)
    r = {}
    for k, (a, b) in {'lia': (1800, 1849), 'pd': (2000, 2019)}.items():
        bz = np.mean(list(mb.series(Z, list(range(a, b + 1))).values()), axis=0)
        r[f'ela_{k}'] = zero_cross(Z, bz)
        r[f'gabl_{k}'] = gabl(Z, bz, r[f'ela_{k}'])
    if wp is not None:
        zs = wp.columns.values
        years = [int(y) for y in wp.index]
        bm = mb.series(zs, years)
        g_m, g_o, de = [], [], []
        for y, row in wp.iterrows():
            ok = row.notna().values
            if ok.sum() < 4:
                continue
            zo, bo = zs[ok], row.values[ok]
            eo = zero_cross(zo, bo)
            eo_c = zo.max() if (np.isnan(eo) and bo.mean() < 0) else eo
            if np.isnan(eo_c):
                continue
            bmy = bm[int(y)][ok]
            em = zero_cross(zo, bmy)
            em_c = zo.max() if (np.isnan(em) and bmy.mean() < 0) else em
            g_o.append(gabl(zo, bo, eo_c))
            g_m.append(gabl(zo, bmy, eo_c))
            de.append(em_c - eo_c)
        r.update(gabl_wgms_mod=np.nanmedian(g_m), gabl_wgms_obs=np.nanmedian(g_o),
                 dela_wgms=np.nanmedian(de), n_wgms=len(g_o))
    return r


def zscores(ds, i):
    pred, obs, err = ds.pred.values[i], ds.obs.values, ds.obs_err.values
    t = list(ds.target.values)
    return {f'z_{n}': (pred[j] - obs[j]) / err[j] for j, n in enumerate(t)}


def one_wgms(args):
    f, wd = args
    import glacier_lab as lab
    from oggm import GlacierDirectory
    lab.setup([], working_dir=wd)
    ds = xr.open_dataset(f).load()
    rid = ds.attrs['rgi_id']
    name, wp = wgms_profile(rid)
    gdir = GlacierDirectory(rid)
    rows = []
    for i in range(ds.sizes['particle']):
        if str(ds.error.values[i]).strip():
            continue
        p = dict(melt_f=float(ds.melt_f[i]), prcp_fac=float(ds.prcp_fac[i]),
                 temp_bias=float(ds.temp_bias[i]))
        try:
            r = diag(gdir, p, {}, wp)
        except Exception as e:
            print(rid, i, e, flush=True)
            continue
        rows.append(dict(rgi_id=rid, name=name, particle=i, weight=float(ds.weight[i]),
                         **p, **zscores(ds, i), **r))
    print(rid, len(rows), flush=True)
    return rows


def one_lever(args):
    rid, wd = args
    import glacier_lab as lab
    from oggm import GlacierDirectory
    lab.setup([], working_dir=wd)
    gdir = GlacierDirectory(rid)
    name, wp = wgms_profile(rid)
    rows = []
    for tag in TAGS:
        f = f'{CALIB}/{rid}_{tag}.nc'
        if not os.path.exists(f):
            continue
        ds = xr.open_dataset(f).load()
        levers = ast.literal_eval(ds.attrs.get('levers', '{}') or '{}')
        order = np.argsort(-ds.weight.values)[:NTOP]
        for rank, i in enumerate(order):
            if str(ds.error.values[i]).strip() or ds.weight.values[i] <= 0:
                continue
            p = dict(melt_f=float(ds.melt_f[i]), prcp_fac=float(ds.prcp_fac[i]),
                     temp_bias=float(ds.temp_bias[i]))
            try:
                r = diag(gdir, p, levers, wp)
            except Exception as e:
                print(rid, tag, i, e, flush=True)
                continue
            rows.append(dict(rgi_id=rid, name=name, tag=tag, rank=rank, particle=int(i),
                             weight=float(ds.weight[i]), **p, **zscores(ds, i), **r))
    print(rid, len(rows), flush=True)
    return rows


if __name__ == '__main__':
    part = sys.argv[1]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    import glacier_lab as lab
    wd = os.environ.get('LAB_WD') or '/tmp/claude-10006/ela_henz_wd'
    if part == 'wgms':
        files = sorted(glob.glob(f'{WGMS_RUN}/RGI60-11.*_wgms_v8_pf35.nc'))
        ids = [os.path.basename(f)[:14] for f in files]
        func, jobs, out = one_wgms, [], f'{HERE}/out/grad_wgms_particles.csv'
        for f, rid in zip(files, ids):
            try:
                lab.setup([rid], working_dir=wd)
                jobs.append((f, wd))
            except Exception as e:
                print(rid, 'no gdir:', e)
    else:
        ids = [l.strip() for l in open(f'{ROOT}/lia_geometry/test_ids.txt') if l.strip()]
        lab.setup(ids, working_dir=wd)
        func, jobs, out = one_lever, [(r, wd) for r in ids], \
            f'{HERE}/out/grad_lever_particles.csv'
    with mp.get_context('spawn').Pool(nproc) as pool:
        res = pool.map(func, jobs)
    df = pd.DataFrame([r for rr in res for r in rr])
    df.to_csv(out, index=False)
    print('done', len(df))

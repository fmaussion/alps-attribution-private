"""Single-glacier forward runs with switchable model levers (valley reach tests).

Gdir: the round 7 AdaPBS L4 (lmr_gdirs_v8_202610/adapbs/pf3.5_mf5_lam12_adapbs_a5v10),
settings = the top particle (melt_f, prcp_fac, temp_bias), climate_historical = HIST
ens010 (LAPrec), runs 1500 -> 2025 as round 7. The gdirs are read from the L5 state tree
(lmr_gdirs_v8_202610/states/a5v10_1850, on top of that L4), which also holds the HIST
climate of the 5 state members: `member=118` runs with climate_historical_hist_ens118
(023 / 007 / 083 / 169 / 118); default ens010. Levers (any combination):

- lam_ds:     lambda of the trapezoid of the ice-free downstream (valley) part of the
              flowline (default: the glacier's lambda, 12). Its bottom width w0 is refit
              to the valley cross-section with OGGM's own formula
              (centerlines._trapezoidal_bottom_width_from_terrain_cross_section_area).
- w0_min:     minimum bottom width of that valley trapezoid (OGGM: 50 m).
- lam_gl:     lambda of the glacier part: the inversion is redone with it (glen_a
              refit so that the inversion volume == the reference volume of
              observations.yml), then the model flowline is rebuilt; the valley w0 is
              refit with lam_ds (default: lam_gl).
- adapt:      alpha: no rectangular fallback in the inversion; those points (most of
              the tongue with lambda 12) get a near-V trapezoid with bottom width
              alpha * w and their own lambda (see _adapt_rect). Implies lam_gl (12).
- vol_fac:    factor on the reference volume of the inversion (glen_a refit; implies
              lam_gl 12 if not given). lab_calib scales the volume target too.
- glen_a_fac: factor on the gdir's (inversion-calibrated) glen_a, forward run only.
- temp_grad:  temperature lapse rate (K/m; OGGM -0.0065).
- pgrad:      precipitation gradient, fraction per 100 m around the glacier's mean
              RGI-date elevation (P(z) = P (1 + pgrad (z - z_mean) / 100), >= 0);
              prcp_fac is then the factor at z_mean.
- snow:       1 = OGGM's surface type model (SfcTypeTIModel, monthly buckets, snow
              melt_f = 0.5 x ice melt_f; melt_f is then the ice melt factor).
- melt_f, prcp_fac, temp_bias: override the calibration.
- cl:         1 = OGGM centerlines (multiple flowlines, FluxBasedModel) instead of the
              elevation band flowline: gdirs from setup_centerlines() (OGGM's L2
              centerlines tree, border 160, OGGM default lambda 2), with the climate,
              observations and static calibration of the elevation band gdir, the
              inversion redone with glen_a refit to the same reference volume.
- tpert:      name of a temperature perturbation series, forcing/<tpert>.csv (year,
              dT in K): dT is added to every month of that year (all glaciers).

Each run returns yearly length / area_min_h / volume and the terminus elevation (bed at
the last grid point with ice > 2 m; the length is counted along the flowline).

    PYTHONPATH=oggm_adapbs $LOCAL_PY glacier_lab.py RGI60-11.00897 [lever=value ...]
"""
import os
import sys
import copy
import tempfile

import numpy as np
import pandas as pd
import xarray as xr
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter1d

import oggm.cfg as cfg
from oggm import utils, workflow, tasks
from oggm.core import centerlines
from oggm.core.centerlines import Centerline
from oggm.core.flowline import MixedBedFlowline, FluxBasedModel
from oggm.core.massbalance import (MonthlyTIModel, SfcTypeTIModel,
                                   MultipleFlowlineMassBalance)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('LMR_ROOT', '/home/www/fmaussion/runs/lmr_2025')
STATES_URL = ('https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/'
              'lmr_gdirs_v8_202610/states/a5v10_1850/')
TREE_URL = ('https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/'
            'lmr_gdirs_v8_202610/adapbs/pf3.5_mf5_lam12_adapbs_a5v10/')
PARAMS = f'{ROOT}/lmr_gdirs_v8_202610/exps/pf3.5_mf5_lam12/params.cfg'
YS = 1500
HMIN = 2.


def setup(rgi_ids, working_dir=None, tree_url=STATES_URL, level=5):
    cfg.initialize(file=PARAMS, logging_level='WARNING')
    cfg.PARAMS['border'] = 240
    cfg.PARAMS['use_multiprocessing'] = False
    cfg.PARAMS['continue_on_error'] = False
    cfg.PARAMS['store_diagnostic_variables'] = ['volume', 'area', 'area_min_h',
                                                'length', 'mass']
    cfg.PARAMS['min_ice_thick_for_area'] = HMIN
    cfg.PARAMS['min_ice_thick_for_length'] = HMIN
    wd = working_dir or os.environ.get('LAB_WD') or tempfile.mkdtemp(prefix='lab_')
    cfg.PATHS['working_dir'] = wd
    os.makedirs(f'{wd}/cache/cluster.klima.uni-bremen.de', exist_ok=True)
    lnk = f'{wd}/cache/cluster.klima.uni-bremen.de/~fmaussion'
    if not os.path.exists(lnk):
        os.symlink('/home/www/fmaussion', lnk)
    if isinstance(rgi_ids, str):
        rgi_ids = [rgi_ids]
    if not rgi_ids:
        return []
    return workflow.init_glacier_directories(rgi_ids, from_prepro_level=level,
                                             prepro_base_url=tree_url,
                                             prepro_rgi_version='62', prepro_border=240)


def n_glacier_points(gdir):
    """Number of grid points of the glacier part (the rest is the downstream line)."""
    return gdir.read_store('inversion_flowlines')[-1].nx


def valley_terrain(gdir):
    """Parabola shape and terrain height of the downstream line (as OGGM's L2 did)."""
    tpl = gdir.read_store('inversion_flowlines')[-1]
    cl = gdir.read_store('downstream_line')['downstream_line']
    cl = Centerline(cl, dx=tpl.dx, map_dx=gdir.grid.dx)
    with utils.ncDataset(gdir.get_filepath('gridded_data')) as nc:
        topo = nc.variables['topo_smoothed'][:]
        ny, nx = topo.shape
    itp = RegularGridInterpolator((np.arange(0, ny - 0.1, 1), np.arange(0, nx - 0.1, 1)),
                                  topo.astype(np.float64))
    bs, th = centerlines._parabolic_bed_from_topo(gdir, cl, itp)
    return np.asarray(bs), np.asarray(th)


class PGradTIModel(MonthlyTIModel):
    """MonthlyTIModel with a linear relative precipitation gradient."""
    pgrad = 0.     # per 100 m
    z_ref = 0.

    def _get_climate_for_index(self, heights, pok):
        t, tm, p, ps = super()._get_climate_for_index(heights, pok)
        f = np.clip(1 + self.pgrad * (np.asarray(heights) - self.z_ref) / 100, 0, None)
        if np.ndim(p) == 2:
            f = f[:, None]
        return t, tm, p * f, ps * f


class TPertTIModel(MonthlyTIModel):
    """MonthlyTIModel with a yearly temperature perturbation added to every month."""
    dT = None      # pd.Series indexed by year (K); missing years = 0

    def __init__(self, gdir, **kwargs):
        super().__init__(gdir, **kwargs)
        self.temp = self.temp + self.dT.reindex(self.years).fillna(0).values


TPERT_DIR = os.path.join(ROOT, 'lia_geometry', 'forcing')


def read_tpert(name):
    d = pd.read_csv(os.path.join(TPERT_DIR, f'{name}.csv'), index_col=0)
    return d.iloc[:, 0]


class SnowTIModel(SfcTypeTIModel):
    """SfcTypeTIModel on monthly climate, as needed here (no-leap calendar)."""

    def __init__(self, gdir, settings_filesuffix='', fl=None, **kwargs):
        kwargs.setdefault('use_leap_years', False)
        super().__init__(gdir, settings_filesuffix=settings_filesuffix, fl=fl,
                         mb_model_class=MonthlyTIModel, climate_resolution='monthly',
                         aging_frequency='monthly', **kwargs)


def z_mean(gdir):
    fl = gdir.read_store('model_flowlines')[-1]
    a = np.where(fl.thick > 0, fl.widths_m, 0)
    return float(np.average(fl.surface_h, weights=a))


_LAM_CACHE = {}


def lam_sfx(lam_gl, adapt=None, vol_fac=1.):
    return (f'_lam{lam_gl:g}' + ('' if adapt is None else f'_a{adapt:g}') +
            ('' if float(vol_fac) == 1 else f'_v{vol_fac:g}'))


def _adapt_rect(gdir, sfx, glen_a, alpha):
    """Replace OGGM's rectangular fallback points by a near-V trapezoid.

    Where the lambda trapezoid has no solution (thickness > width / lambda), OGGM's
    inversion uses a rectangle, which cannot widen when it thickens. Here these points
    get a trapezoid with bottom width alpha * w instead: section (1 + alpha) / 2 w h,
    same SIA flux as OGGM's inversion (fs = 0), so
        h = (flux / ((1 + alpha) / 2 w fd (rho g slope)^n))^(1 / (n + 2)),
    and a per-point lambda (1 - alpha) w / h. Returns thick, volume, lambdas (nan where
    unchanged) and the mask of changed points. glen_a is unused (kept for the call).
    """
    inv = gdir.read_store('inversion_output', filesuffix=sfx)[-1]
    cl = gdir.read_store('inversion_input')[-1]
    n = gdir.settings['glen_n']
    w = cl['width']
    r = inv['is_rectangular'] & (inv['thick'] > 0)
    thick, volume = inv['thick'].copy(), inv['volume'].copy()
    # the SIA solution scales as section^(-1/(n+2)): applied to OGGM's (filtered)
    # rectangle thickness, identical to solving the flux again (checked, 2026-11-03)
    h = thick[r] * (2 / (1 + alpha)) ** (1 / (n + 2))
    thick[r] = h
    volume[r] = (1 + alpha) / 2 * w[r] * h * cl['dx']
    lam = np.full(len(thick), np.nan)
    lam[r] = (1 - alpha) * w[r] / h
    return thick, volume, lam, r


def prepare_lambda(gdir, lam_gl, adapt=None, vol_fac=1.):
    """Inversion + model flowline with trapezoid lambda lam_gl; returns inversion_glen_a.

    adapt: alpha of _adapt_rect (no rectangular fallback points), or None (OGGM).
    """
    from scipy.optimize import brentq
    from oggm.core import inversion, flowline
    key = (gdir.rgi_id, float(lam_gl), adapt, float(vol_fac))
    if key in _LAM_CACHE:
        return _LAM_CACHE[key]
    sfx = lam_sfx(lam_gl, adapt, vol_fac)
    # already done (e.g. by the main process before the workers start): reuse it
    fp = gdir.get_filepath('settings', filesuffix=sfx)
    if (os.path.exists(fp) and os.path.exists(
            gdir.get_filepath('model_flowlines', filesuffix=sfx).replace('.pkl', '.npz'))):
        a = float(gdir.read_yml('settings', filesuffix=sfx)['inversion_glen_a'])
        _LAM_CACHE[key] = a
        return a
    gdir.create_new_settings(sfx, data={'trapezoid_lambdas': float(lam_gl)},
                             parent_filesuffix='', ignore_existing=True, overwrite=True)
    v_ref = gdir.observations['ref_volume_m3']['value'] * vol_fac
    # init_present_time_glacier reads inversion_flowlines with the same suffix
    gdir.write_store(gdir.read_store('inversion_flowlines'), 'inversion_flowlines',
                     filesuffix=sfx)

    def invert(glen_a):
        inversion.mass_conservation_inversion(gdir, settings_filesuffix=sfx, glen_a=glen_a,
                                              output_filesuffix=sfx, t_lambda=float(lam_gl))
        inversion.filter_inversion_output(gdir, settings_filesuffix=sfx,
                                          input_filesuffix=sfx, output_filesuffix=sfx)
        if adapt is None:
            return sum(c['volume'].sum() for c in gdir.read_store('inversion_output',
                                                                   filesuffix=sfx))
        return _adapt_rect(gdir, sfx, glen_a, adapt)[1].sum()

    log_a = brentq(lambda la: invert(10 ** la) - v_ref, -27, -21, xtol=1e-4)
    glen_a = 10 ** log_a
    invert(glen_a)
    flowline.init_present_time_glacier(gdir, settings_filesuffix=sfx, input_filesuffix=sfx,
                                       output_filesuffix=sfx)
    if adapt is not None:
        thick, volume, lam_i, r = _adapt_rect(gdir, sfx, glen_a, adapt)
        fl = gdir.read_store('model_flowlines', filesuffix=sfx)[-1]
        ng = len(thick)
        lam, sec, bed = fl._lambdas.copy(), fl.section.copy(), fl.bed_h.copy()
        lam[:ng][r] = lam_i[r]
        sec[:ng][r] = volume[r] / fl.dx_meter
        bed[:ng][r] = fl.surface_h[:ng][r] - thick[r]
        is_trap = fl.is_trapezoid.copy()
        is_trap[:ng][r] = True
        nfl = MixedBedFlowline(line=fl.line, dx=fl.dx, map_dx=fl.map_dx,
                               surface_h=fl.surface_h, bed_h=bed, section=sec,
                               bed_shape=fl.bed_shape, is_trapezoid=is_trap,
                               lambdas=lam, widths_m=fl.widths_m, rgi_id=fl.rgi_id,
                               gdir=gdir)
        gdir.write_store([nfl], 'model_flowlines', filesuffix=sfx)
        gdir.settings_filesuffix = sfx
        gdir.settings['inversion_glen_a'] = glen_a
        gdir.settings_filesuffix = ''
    _LAM_CACHE[key] = glen_a
    return glen_a


CL_URL = ('https://cluster.klima.uni-bremen.de/~oggm/gdirs/oggm_v1.7a/tests_incr/'
          'default_dx/centerlines/')


def setup_centerlines(rgi_ids, working_dir=None, cl_lambda=2.):
    """Centerline gdirs ready to run (see the `cl` lever). Elevation band gdirs go to
    <wd>/el, centerline gdirs to <wd>/cl, which stays the working dir afterwards."""
    import glob
    import shutil
    from scipy.optimize import brentq
    from oggm import GlacierDirectory
    from oggm.core import inversion, flowline
    wd = working_dir or os.environ.get('LAB_WD') or tempfile.mkdtemp(prefix='lab_')
    if isinstance(rgi_ids, str):
        rgi_ids = [rgi_ids]
    els = setup(rgi_ids, working_dir=f'{wd}/el')
    cfg.PARAMS['border'] = 160
    cfg.PATHS['working_dir'] = f'{wd}/cl'
    os.makedirs(f'{wd}/cl/cache/cluster.klima.uni-bremen.de', exist_ok=True)
    for who in ['~oggm', '~fmaussion']:
        lnk = f'{wd}/cl/cache/cluster.klima.uni-bremen.de/{who}'
        if not os.path.exists(lnk):
            os.symlink(f'/home/www/{who[1:]}', lnk)
    out = []
    for el in els:
        done = os.path.join(el.dir.replace(f'{wd}/el', f'{wd}/cl'), 'model_flowlines.npz')
        if os.path.exists(done):
            out.append(GlacierDirectory(el.rgi_id))
            continue
        gd = workflow.init_glacier_directories([el.rgi_id], from_prepro_level=2,
                                               prepro_base_url=CL_URL,
                                               prepro_rgi_version='62',
                                               prepro_border=160)[0]
        for f in glob.glob(el.dir + '/climate_historical*.nc') + [el.dir + '/observations.yml']:
            shutil.copy(f, gd.dir)
        s = el.read_yml('settings')
        keep = ['mb_global_params', 'baseline_climate_source', 'reference_mb',
                'reference_mb_err', 'reference_period', 'bias']
        for k in keep:
            if k in s:
                gd.settings[k] = s[k]
        for p in ['melt_f', 'prcp_fac', 'temp_bias']:
            gd.settings[p] = float(s[f'adapbs_static_{p}'])
            gd.settings[f'adapbs_static_{p}'] = float(s[f'adapbs_static_{p}'])
        gd.settings['trapezoid_lambdas'] = float(cl_lambda)
        gd.settings['evolution_model'] = 'FluxBased'
        gd.settings['lab_centerlines'] = True
        from oggm import tasks as _t
        _t.apparent_mb_from_any_mb(gd)
        _t.prepare_for_inversion(gd)
        v_ref = gd.observations['ref_volume_m3']['value']
        la = brentq(lambda x: inversion.mass_conservation_inversion(
            gd, glen_a=10 ** x, write=False) - v_ref, -27, -21, xtol=1e-4)
        inversion.mass_conservation_inversion(gd, glen_a=10 ** la)
        inversion.filter_inversion_output(gd)
        flowline.init_present_time_glacier(gd)
        out.append(gd)
    return out


def modify_flowlines(gdir, lam_ds=None, w0_min=None, fl_suffix=''):
    """The RGI-date model flowline with another valley trapezoid."""
    fl = gdir.read_store('model_flowlines', filesuffix=fl_suffix)[-1]
    if lam_ds is None and w0_min is None:
        return [fl]
    ng = n_glacier_points(gdir)
    lam = fl._lambdas.copy()
    widths = fl.widths_m.copy()
    ds = slice(ng, fl.nx)
    lam_ds = lam[ng] if lam_ds is None else lam_ds
    w0_min = cfg.PARAMS['trapezoid_min_bottom_width'] if w0_min is None else w0_min
    bs, th = valley_terrain(gdir)
    assert len(bs) == fl.nx - ng, (len(bs), fl.nx, ng)
    # OGGM's own interpolation of missing values (border points)
    bs = pd.Series(bs).interpolate().bfill().ffill().values
    th = pd.Series(th).interpolate().bfill().ffill().values
    w0 = centerlines._trapezoidal_bottom_width_from_terrain_cross_section_area(
        th, bs, np.full(len(bs), lam_ds), w0_min)
    assert np.all(fl.thick[ds] == 0)
    lam[ds] = lam_ds
    widths[ds] = w0
    nfl = MixedBedFlowline(line=fl.line, dx=fl.dx, map_dx=fl.map_dx,
                           surface_h=fl.surface_h, bed_h=fl.bed_h, section=fl.section,
                           bed_shape=fl.bed_shape, is_trapezoid=fl.is_trapezoid,
                           lambdas=lam, widths_m=widths, rgi_id=fl.rgi_id, gdir=gdir)
    return [nfl]


def run(gdir, suffix='_lab', lam_ds=None, w0_min=None, glen_a_fac=None, temp_grad=None,
        melt_f=None, prcp_fac=None, temp_bias=None, pgrad=None, snow=None, lam_gl=None,
        adapt=None, member=None, cl=None, tpert=None, vol_fac=None, ys=YS,
        store_geom=False, **kw):
    """One forward run; returns a yearly DataFrame (and keeps the run files)."""
    over = {k: float(v) for k, v in dict(melt_f=melt_f, prcp_fac=prcp_fac,
                                         temp_bias=temp_bias,
                                         temp_default_gradient=temp_grad).items()
            if v is not None}
    if temp_grad is not None:   # also in mb_global_params, or OGGM's calib check fails
        over['mb_global_params'] = dict(gdir.settings['mb_global_params'],
                                        temp_default_gradient=float(temp_grad))
    fl_sfx = ''
    if (adapt is not None or vol_fac is not None) and lam_gl is None:
        lam_gl = 12.
    vol_fac = 1. if vol_fac is None else float(vol_fac)
    if lam_gl is not None:
        over['inversion_glen_a'] = prepare_lambda(gdir, lam_gl, adapt=adapt, vol_fac=vol_fac)
        over['trapezoid_lambdas'] = float(lam_gl)
        fl_sfx = lam_sfx(lam_gl, adapt, vol_fac)
        lam_ds = lam_gl if lam_ds is None else lam_ds
    gdir.create_new_settings(suffix, data=over, parent_filesuffix='',
                             ignore_existing=True, overwrite=True)
    is_cl = bool(gdir.settings['lab_centerlines']) if 'lab_centerlines' in gdir.settings else False
    if is_cl:
        assert lam_ds is None and lam_gl is None and adapt is None and w0_min is None
        fls = gdir.read_store('model_flowlines')
        kw.setdefault('evolution_model', FluxBasedModel)
    else:
        fls = modify_flowlines(gdir, lam_ds=lam_ds, w0_min=w0_min, fl_suffix=fl_sfx)
    mb_cls = MonthlyTIModel
    if tpert:
        assert not pgrad and not snow, 'tpert + pgrad / snow not implemented'
        TPertTIModel.dT = read_tpert(tpert)
        mb_cls = TPertTIModel
    if pgrad:
        PGradTIModel.pgrad = float(pgrad)
        PGradTIModel.z_ref = z_mean(gdir)
        mb_cls = PGradTIModel
    mb = None
    cis = None if member is None or int(member) == 10 else f'_hist_ens{int(member):03d}'
    if snow:
        assert not pgrad, 'snow + pgrad not implemented'
        mb = MultipleFlowlineMassBalance(gdir, fls=copy.deepcopy(fls),
                                         mb_model_class=SnowTIModel,
                                         filename='climate_historical',
                                         input_filesuffix=cis,
                                         settings_filesuffix=suffix)
    tasks.run_from_climate_data(gdir, ys=ys, climate_filename='climate_historical',
                                climate_input_filesuffix=cis,
                                settings_filesuffix=suffix, output_filesuffix=suffix,
                                init_model_fls=copy.deepcopy(fls), glen_a_fac=glen_a_fac,
                                mb_model_class=mb_cls, mb_model=mb,
                                store_model_geometry=store_geom, **kw)
    with xr.open_dataset(gdir.get_filepath('model_diagnostics', filesuffix=suffix)) as d:
        d = d.load()
    fl = fls[-1]
    out = pd.DataFrame({'volume_km3': d.volume_m3.values * 1e-9,
                        'area_km2': d.area_min_h_m2.values * 1e-6,
                        'length_m': d.length_m.values,
                        'mass_kg': d.mass_kg.values}, index=d.time.values.astype(int))
    idx = np.clip(np.round(out.length_m / fl.dx_meter).astype(int) - 1, 0, fl.nx - 1)
    out['z_term'] = fl.bed_h[idx]
    out.loc[out.length_m == 0, 'z_term'] = np.nan
    return out


def summarise(gdir, df):
    """Present-day fit and LIA numbers of one run."""
    obs = gdir.observations
    ty = int(obs['ref_volume_m3']['year'])
    dm = df.mass_kg.loc[2020] - df.mass_kg.loc[2000]
    lia = df.loc[1800:1875]
    i = lia.area_km2.idxmax()
    return dict(dmdtda=dm / gdir.rgi_area_m2 / 20, dmdtda_obs=obs['ref_mb']['value'],
                A_rgi=df.area_km2.loc[ty], A_rgi_obs=gdir.rgi_area_km2,
                V_rgi=df.volume_km3.loc[ty], V_rgi_obs=obs['ref_volume_m3']['value'] * 1e-9,
                L_rgi=df.length_m.loc[ty], z_rgi=df.z_term.loc[ty],
                A_lia=lia.area_km2.max(), V_lia=lia.volume_km3.loc[i], yr_lia=i,
                L_lia=lia.length_m.loc[i], z_lia=lia.z_term.loc[i],
                dL=lia.length_m.loc[i] - df.length_m.loc[ty],
                dz=lia.z_term.loc[i] - df.z_term.loc[ty],
                dA_0315=df.area_km2.loc[2016] / df.area_km2.loc[2004] - 1)


if __name__ == '__main__':
    rid = sys.argv[1]
    def _val(v):
        try:
            return float(v)
        except ValueError:
            return v
    levers = {k: _val(v) for k, v in (a.split('=') for a in sys.argv[2:])}
    gd = setup_centerlines(rid)[0] if levers.get('cl') else setup(rid)[0]
    df = run(gd, **levers)
    pd.set_option('display.width', 200)
    print(pd.Series(summarise(gd, df)).round(3))

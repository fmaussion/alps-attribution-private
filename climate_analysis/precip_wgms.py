"""Does the HIST precipitation choice improve the match with WGMS mass balance?

Fixed-geometry test on the WGMS glaciers of 11-01 with >= MIN_YEARS annual
balances in 1953-2020. Gdirs: v5 `lam8_jjas` (border 160; complete L3 gdirs
that the local OGGM can read, unlike the incremental v7 ones). Their climate
is `jjas_hists_v20261005` ens183 temperature, identical to the current shared
HIST temperature from 1900, and ens183 precip. lambda 8 and prcp_fac 2.5
instead of the round5/6 lambda 12 / 3.5: irrelevant for a comparison between
precip variants at fixed geometry. For each precip variant, only the
precipitation of the climate file is swapped (same cell, same temperature):
- `ens148`: the current shared random series (round5/6 HIST);
- `mira`: Mira's ERA5-based file (data/orig/era5_precip/P_monthly_ERA.nc);
- `era5`: real ERA5 monthly tp (OGGM flattened, 1940-2025), raw;
- `laprec`: LAPrec1871 (1871-2023), mean of the 5 km cells in the 0.25 deg
  forcing cell; `laprec5k`: the 5 km cell nearest the glacier (laprec.py);
- `rnd###`: N_RANDOM other member series, as a null distribution.
Each variant is recalibrated the same way: melt_f only (prcp_fac and
temp_bias of the gdir kept) so that the fixed-geometry (inversion
flowlines) MB matches the glacier's Hugonnet 2000-2020 value. If melt_f
cannot reach it, melt_f is put at the bound and temp_bias is solved instead.

The model MB is computed monthly and summed into WGMS hydrological years
(Oct Y-1 to Sep Y; the params.cfg has hydro_month_nh = 10, so OGGM's years
are already these): annual, winter (Oct-Apr) and summer (May-Sep), against
WGMS ANNUAL / WINTER / SUMMER_BALANCE. Metrics: r, r of the linearly
detrended series (removes the shared warming trend, which is the
temperature's), RMSE, std ratio.

Caveat: the temperature is HIST (one JJAS anomaly per year in all 12 months
from 1900), so the winter temperature has no observed variability.

Outputs in precip_wgms/: stats.csv (per glacier, variant, season), mb.csv
(the series), calib.csv, figs. Working dir _wd_precip_wgms/ (gdirs).
Usage: python precip_wgms.py
"""
import os
import warnings

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq

import oggm.cfg as cfg
from oggm import utils, workflow
from oggm.core.massbalance import MultipleFlowlineMassBalance

import laprec

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = utils.mkdir(os.path.join(HERE, 'precip_wgms'))
EXP = 'lam8_jjas'
EXP_DIR = f'{ROOT}/lmr_gdirs_v5_202610/exps/{EXP}'
GDIR_URL = f'https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/exps/{EXP}/'
BORDER = 160
GDIR_MEMBER = 183   # precip member of the gdir's own climate (sanity check)
STATS = f'{ROOT}/round5/filtered_ens/ens_pf3.5_mf5_lam12/glacier_statistics_reg11.csv'
P_ORIG = f'{ROOT}/data/orig/lmr_seas_fullsplit_oldBE/P_monthly_ens{{:03d}}.nc'
P_MIRA = f'{ROOT}/data/orig/era5_precip/P_monthly_ERA.nc'
ERA5 = ('/home/users/fmaussion/www_oggm/climate/era5/monthly/v1.2/flattened/'
        'era5_tp_global_monthly_1940_2025_flat_glaciers_v2026.01.14.nc')
SHARED = 148
N_RANDOM = 20
MIN_YEARS = 30
Y0, Y1 = 1953, 2020
SEASONS = ['annual', 'winter', 'summer']   # Oct-Sep, Oct-Apr, May-Sep


def wgms_glaciers():
    links, d = utils.get_wgms_files()
    st = pd.read_csv(STATS, index_col=0)
    out = {}
    for _, r in links.iterrows():
        rid = r.RGI60_ID
        if rid not in st.index:          # 11-01 common subset only
            continue
        f = os.path.join(d, f'mbdata_WGMS-{int(r.WGMS_ID):05d}.csv')
        if not os.path.exists(f):
            continue
        df = pd.read_csv(f).set_index('YEAR').loc[Y0:Y1]
        if df.ANNUAL_BALANCE.notna().sum() >= MIN_YEARS:
            out[rid] = (r.NAME, df[['ANNUAL_BALANCE', 'WINTER_BALANCE', 'SUMMER_BALANCE']])
    return out


def read_cells(f, lats, lons, var='P_monthly'):
    """mm/month at the nearest cells, (glacier, year 1..2025, month)."""
    with xr.open_dataset(f, decode_times=False) as ds:
        ilat = np.abs(ds.lat.values[:, None] - lats).argmin(0)
        ilon = np.abs(ds.lon.values[:, None] - lons).argmin(0)
        da = ds[var].isel(lat=xr.DataArray(ilat, dims='g'), lon=xr.DataArray(ilon, dims='g'))
        a = da.transpose('g', 'year', 'month').values.astype(float) * 1000
        assert int(ds.year[0]) == 0
        return a[:, 1:], ds.lat.values[ilat], ds.lon.values[ilon]


def read_era5(clats, clons):
    """Real ERA5, mm/month, (glacier, year 1940..2025, month)."""
    ds = xr.open_dataset(ERA5)
    plon = ds.longitude.values
    plon = np.where(plon > 180, plon - 360, plon)
    plat = ds.latitude.values
    out = []
    for la, lo in zip(clats, clons):
        k = np.where((np.abs(plat - la) < 1e-3) & (np.abs(plon - lo) < 1e-3))[0]
        assert len(k) == 1, (la, lo)
        s = ds.tp.isel(points=k[0]).to_series()
        out.append((s * 1000 * s.index.days_in_month).values.reshape(-1, 12))
    return np.stack(out)


def write_variant(gdir, sfx, p_year_month, first_year):
    """Copy the gdir climate, replacing prcp where p is given (from first_year)."""
    fsrc = gdir.get_filepath('climate_historical')
    with xr.open_dataset(fsrc) as ds:
        ds = ds.load()
    yrs = ds['time.year'].values
    mon = ds['time.month'].values
    p = ds.prcp.values.copy()
    sel = yrs >= first_year
    iy = yrs[sel] - first_year
    ok = iy < p_year_month.shape[0]
    idx = np.where(sel)[0][ok]
    p[idx] = p_year_month[iy[ok], mon[sel][ok] - 1]
    # OGGM does not like negative precip (the LMR-type files have a few)
    ds['prcp'].values = np.clip(p, 0, None)
    ds.to_netcdf(gdir.get_filepath('climate_historical', filesuffix=sfx))


def monthly_specific_mb(gdir, mbmod, years):
    """kg m-2 per month on the inversion flowlines, (OGGM year, OGGM month).

    With hydro_month_nh = 10 (params.cfg), OGGM year Y = Oct Y-1 to Sep Y
    (= the WGMS year) and month index 1 = October.
    """
    assert cfg.PARAMS['hydro_month_nh'] == 10
    fls = mbmod.fls
    area = sum((fl.widths_m * fl.dx_meter).sum() for fl in fls)
    out = np.zeros((len(years), 12))
    for i, y in enumerate(years):
        for m in range(12):
            fy = utils.date_to_floatyear(y, m + 1)
            tot = 0.
            for fl, flmod in zip(fls, mbmod.flowline_mb_models):
                # m ice s-1, over the actual seconds of this month
                mb = flmod.get_monthly_mb(fl.surface_h, year=fy)
                tot += (mb * fl.widths_m * fl.dx_meter).sum() * flmod.sec_in_month(year=fy)
            out[i, m] = tot / area * cfg.PARAMS['ice_density']
    return out


def calibrate(gdir, sfx, settings):
    obs = gdir.observations['ref_mb']
    y0, y1 = [int(d[:4]) for d in obs['period'].split('_')]
    yrs = np.arange(y0, y1)

    def mismatch(melt_f, temp_bias):
        mod = MultipleFlowlineMassBalance(
            gdir, use_inversion_flowlines=True, input_filesuffix=sfx,
            melt_f=melt_f, temp_bias=temp_bias, prcp_fac=settings['prcp_fac'],
            check_calib_params=False)
        return mod.get_specific_mb(year=yrs).mean() - obs['value']

    lo, hi = cfg.PARAMS['melt_f_min'], cfg.PARAMS['melt_f_max']
    tb = settings['temp_bias']
    f_lo, f_hi = mismatch(lo, tb), mismatch(hi, tb)
    if f_lo * f_hi < 0:
        return brentq(mismatch, lo, hi, args=(tb,), xtol=1e-3), tb, 'melt_f'
    mf = lo if abs(f_lo) < abs(f_hi) else hi
    tb = brentq(lambda t: mismatch(mf, t), tb - 8, tb + 8, xtol=1e-3)
    return mf, tb, 'temp_bias'


def hydro(mb, years):
    """(OGGM hydro year, hydro month) -> DataFrame of the WGMS seasons.

    Hydro month index 0..6 = Oct..Apr (winter), 7..11 = May..Sep (summer).
    """
    return pd.DataFrame({'annual': mb.sum(axis=1), 'winter': mb[:, :7].sum(axis=1),
                         'summer': mb[:, 7:].sum(axis=1)}, index=years)


def metrics(mod, obs):
    ok = obs.notna() & mod.notna()
    m, o = mod[ok], obs[ok]
    if len(o) < 15:
        return None
    t = o.index.values
    dm = m - np.polyval(np.polyfit(t, m, 1), t)
    do = o - np.polyval(np.polyfit(t, o, 1), t)
    return {'n': len(o), 'r': np.corrcoef(m, o)[0, 1], 'r_detr': np.corrcoef(dm, do)[0, 1],
            'rmse': np.sqrt(((m - o) ** 2).mean()), 'bias': (m - o).mean(),
            'std_ratio': m.std() / o.std()}


if __name__ == '__main__':
    warnings.filterwarnings('ignore', category=RuntimeWarning)
    gl = wgms_glaciers()
    print(f'{len(gl)} WGMS glaciers with >= {MIN_YEARS} yr in {Y0}-{Y1}')

    cfg.initialize(file=f'{EXP_DIR}/params.cfg', logging_level='WARNING')
    cfg.PARAMS['border'] = BORDER
    cfg.PARAMS['use_multiprocessing'] = False
    cfg.PATHS['working_dir'] = utils.mkdir(os.path.join(HERE, '_wd_precip_wgms'))
    gdirs = workflow.init_glacier_directories(list(gl), from_prepro_level=3,
                                              prepro_base_url=GDIR_URL,
                                              prepro_rgi_version='62',
                                              prepro_border=BORDER)
    lats = np.array([g.cenlat for g in gdirs])
    lons = np.array([g.cenlon for g in gdirs])

    # Precip variants at each glacier's cell, (glacier, year from first_year, month)
    shared, clat, clon = read_cells(P_ORIG.format(SHARED), lats, lons)
    own = read_cells(P_ORIG.format(GDIR_MEMBER), lats, lons)[0]
    variants = {'ens148': (shared, 1)}
    variants['mira'] = (read_cells(P_MIRA, lats, lons)[0], 1)
    variants['era5'] = (read_era5(clat, clon), 1940)
    lp, lplon, lplat, _ = laprec.load()
    variants['laprec'] = (laprec.box_series(lp, lplon, lplat, clat, clon), laprec.Y0)
    variants['laprec5k'] = (laprec.nearest_series(lp, lplon, lplat, lats, lons), laprec.Y0)
    del lp
    members = [int(os.path.basename(f)[-6:-3]) for f in sorted(
        __import__('glob').glob(P_ORIG.replace('{:03d}', '*')))]
    rnd = [m for m in members if m not in (SHARED, GDIR_MEMBER)][::len(members) // N_RANDOM][:N_RANDOM]
    for m in rnd:
        variants[f'rnd{m:03d}'] = (read_cells(P_ORIG.format(m), lats, lons)[0], 1)

    stats, series, calib = [], [], []
    years = np.arange(Y0, Y1 + 1)   # OGGM hydro years == WGMS years
    for k, gdir in enumerate(gdirs):
        name, obs = gl[gdir.rgi_id]
        settings = {k: gdir.settings[k] for k in ('melt_f', 'prcp_fac', 'temp_bias')}
        # Sanity: the gdir's own precip is GDIR_MEMBER's (raw, kg m-2 month-1)
        with xr.open_dataset(gdir.get_filepath('climate_historical')) as ds:
            p = ds.prcp.sel(time=slice('1953', '2020')).values.reshape(-1, 12)
        dmax = np.abs(p - own[k, 1952:2020]).max()
        assert dmax < 0.05, (gdir.rgi_id, dmax)
        for v, (arr, fy) in variants.items():
            sfx = f'_pw_{v}'
            write_variant(gdir, sfx, arr[k], fy)
            mf, tb, how = calibrate(gdir, sfx, settings)
            calib.append({'rgi_id': gdir.rgi_id, 'name': name, 'variant': v, 'melt_f': mf,
                          'temp_bias': tb, 'calib': how,
                          'melt_f_gdir': settings['melt_f'], 'temp_bias_gdir': settings['temp_bias']})
            mbmod = MultipleFlowlineMassBalance(
                gdir, use_inversion_flowlines=True, input_filesuffix=sfx, melt_f=mf,
                temp_bias=tb, prcp_fac=settings['prcp_fac'], check_calib_params=False)
            h = hydro(monthly_specific_mb(gdir, mbmod, years), years)
            if v == 'ens148':
                # monthly sum == OGGM's annual specific MB?
                ann = mbmod.get_specific_mb(year=years[:3])
                mon = monthly_specific_mb(gdir, mbmod, years[:3]).sum(1)
                assert np.allclose(ann, mon, atol=0.01), (ann, mon)
            for s in SEASONS:
                col = f'{s.upper()}_BALANCE'
                r = metrics(h[s], obs[col].reindex(h.index))
                if r is not None:
                    r.update(rgi_id=gdir.rgi_id, name=name, variant=v, season=s)
                    stats.append(r)
                series.append(pd.DataFrame({'rgi_id': gdir.rgi_id, 'variant': v, 'season': s,
                                            'year': h.index, 'model': h[s].values,
                                            'wgms': obs[col].reindex(h.index).values}))
        print(f'{k + 1}/{len(gdirs)} {name} done', flush=True)

    stats = pd.DataFrame(stats)
    stats.to_csv(f'{OUT}/stats.csv', index=False, float_format='%.4f')
    pd.concat(series).to_csv(f'{OUT}/mb.csv', index=False, float_format='%.1f')
    pd.DataFrame(calib).to_csv(f'{OUT}/calib.csv', index=False, float_format='%.4f')

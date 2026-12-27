"""Glacier geometry at the RGI date and at the LIA, model and observed, per glacier.

One pass over the round 7 L5 state tree (lmr_gdirs_v8_202610/states/a5v10_1850, which
layers L1-L5: DEM, RGI-date flowlines, AdaPBS settings, the 1850 states and the HIST
geometry from them). For each 11-01 glacier:

- model, elevation band flowline (one per glacier), per grid point: bed_h, and for each
  state the surface_h and the area (width x dx where thick > 2 m, as area_min_h) of
  - 'rgi': the RGI-date flowlines (model_flowlines),
  - '<m>_1850': the 1850 state of member m (model_flowlines_<m>_1850),
  - '<m>_liamax': the HIST run of member m from that state, in its year of max
    area_min_h over 1850-1875 (the LIA window is 1800-1875; the model peaks in
    1851-1860, see round6/lia_validation).
- observed, for the glacier that holds the most RGI area of its main LIA outline
  (is_main_lia): the LIA outline and the union of the group's RGI outlines, rasterised
  on this gdir's DEM (Copernicus GLO-30, ~2011-2015, so ice-free ground inside the LIA
  outline below today's glaciers): the DEM elevations in each mask (area per 10 m bin).

Run with the clone of fmaussion/oggm@adapbs (it reads delta trees):
    PYTHONPATH=oggm_adapbs OGGM_DOWNLOAD_CACHE=/home/data/download \
        $LOCAL_PY extract_geometry.py [n_procs]
-> out/geometry_<chunk>.pkl (one per 100-glacier tar bundle; skipped if present).
"""
import os
import sys
import shutil
import pickle
import logging
import warnings

import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr
import rasterio
from rasterio import features

import oggm.cfg as cfg
from oggm import utils, workflow, entity_task
from oggm.core.flowline import FileModel

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
URL = ('https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/lmr_gdirs_v8_202610/'
       'states/a5v10_1850/')
PARAMS = f'{ROOT}/lmr_gdirs_v8_202610/exps/pf3.5_mf5_lam12/params.cfg'
STATES = ['ens023', 'ens007', 'ens083', 'ens169', 'ens118']
LIA_SHP = f'{ROOT}/data/LIA_glacier_outlines_Alps/LIA_Alps_Reinthaler_Paul_2024.shp'
INV = f'{ROOT}/data/inventories'
OUT = f'{HERE}/out'
TMP = os.environ.get('GEOM_TMP', '/tmp/claude-10006/lia_geometry_wd')
ZBINS = np.arange(500, 4900, 10)
HMIN = 2.

log = logging.getLogger(__name__)


def fl_state(fl):
    """Surface and ice area (thick > HMIN) per grid point."""
    a = np.where(fl.thick > HMIN, fl.widths_m * fl.dx_meter, 0.)
    return dict(surface_h=fl.surface_h.astype(np.float32), area=a.astype(np.float32),
                thick=fl.thick.astype(np.float32))


def dem_hist(z, mask, dx):
    zz = z[mask & np.isfinite(z)]
    if zz.size == 0:
        return None
    h, _ = np.histogram(zz, bins=ZBINS)
    return dict(zmin=float(zz.min()), zmax=float(zz.max()), zmed=float(np.median(zz)),
                area=float(zz.size * dx ** 2), hist=(h * dx ** 2).astype(np.float32))


@entity_task(log)
def extract(gdir, groups=None):
    """Model and observed geometry of one glacier (see the module docstring)."""
    out = dict(rgi_id=gdir.rgi_id, rgi_area=gdir.rgi_area_m2)
    fls = gdir.read_store('model_flowlines')
    assert len(fls) == 1, len(fls)
    fl = fls[-1]
    out['dx'] = fl.dx_meter
    out['bed_h'] = fl.bed_h.astype(np.float32)
    out['is_trapezoid'] = fl.is_trapezoid.copy()
    out['rgi'] = fl_state(fl)
    for m in STATES:
        try:
            f1850 = gdir.read_store('model_flowlines', filesuffix=f'_{m}_1850')[-1]
            out[f'{m}_1850'] = fl_state(f1850)
            fp = gdir.get_filepath('model_geometry', filesuffix=f'_hist_{m}')
            with FileModel(fp) as fmod:
                best, ybest = -1, None
                for yr in range(1850, 1876):
                    fmod.run_until(yr)
                    a = np.sum(np.where(fmod.fls[-1].thick > HMIN,
                                        fmod.fls[-1].widths_m, 0)) * fl.dx_meter
                    if a > best:
                        best, ybest = a, yr
                fmod.run_until(ybest)
                st = fl_state(fmod.fls[-1])
                st['year'] = ybest
                out[f'{m}_liamax'] = st
        except Exception as e:  # missing state: glacier failed in that member
            out[f'{m}_err'] = repr(e)

    # Observed: LIA outline + RGI outlines of the group on this DEM
    if groups is not None and gdir.rgi_id in groups:
        lia_geom, rgi_geoms, lia_id = groups[gdir.rgi_id]
        with rasterio.open(gdir.get_filepath('dem')) as src:
            z = src.read(1).astype(np.float64)
            z[z == src.nodata] = np.nan
            tr, crs, shp = src.transform, src.crs, src.shape
        dx = abs(tr.a)
        lia = gpd.GeoSeries([lia_geom], crs='EPSG:32632').to_crs(crs)
        rgi = gpd.GeoSeries(rgi_geoms, crs='EPSG:4326').to_crs(crs).union_all()
        m_lia = features.rasterize([(g, 1) for g in lia], out_shape=shp, transform=tr,
                                   fill=0).astype(bool)
        m_rgi = features.rasterize([(rgi, 1)], out_shape=shp, transform=tr,
                                   fill=0).astype(bool)
        # outlines touching the DEM edge would be cut
        edge = np.zeros(shp, bool)
        edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
        out['obs'] = dict(lia_id=lia_id, lia=dem_hist(z, m_lia, dx),
                          rgi=dem_hist(z, m_rgi, dx),
                          lia_and_rgi=dem_hist(z, m_lia & m_rgi, dx),
                          rgi_outside_lia=float((m_rgi & ~m_lia).sum() * dx ** 2),
                          cut=bool((m_lia & edge).any()))
    return out


def groups_table():
    """{main RGI glacier: (LIA outline geometry, [RGI geoms of the group], LIA_ID)}."""
    s = pd.read_csv(f'{INV}/lia_outlines_summary.csv', index_col=0)
    links = pd.read_csv(f'{INV}/lia_rgi6_links.csv')
    main = links.loc[links.is_main_lia]
    main = main.loc[main.LIA_ID.map(s.status) == 'modelled']
    rgidf = gpd.read_file(utils.get_rgi_region_file('11', version='62')).set_index('RGIId')
    lia = gpd.read_file(LIA_SHP).set_index('LIA_ID')
    out = {}
    for lid, g in main.groupby('LIA_ID'):
        g = g.loc[g.RGIId.isin(rgidf.index)]
        if len(g) == 0:
            continue
        big = rgidf.loc[g.RGIId, 'Area'].idxmax()
        out[big] = (lia.loc[lid, 'geometry'], list(rgidf.loc[g.RGIId, 'geometry']), lid)
    return out


if __name__ == '__main__':
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    cfg.initialize(file=PARAMS, logging_level='WARNING')
    cfg.PARAMS['border'] = 240
    cfg.PARAMS['use_multiprocessing'] = nproc > 1
    cfg.PARAMS['mp_processes'] = nproc
    cfg.PARAMS['continue_on_error'] = True
    cfg.PATHS['working_dir'] = TMP
    os.makedirs(f'{TMP}/cache/cluster.klima.uni-bremen.de', exist_ok=True)
    lnk = f'{TMP}/cache/cluster.klima.uni-bremen.de/~fmaussion'
    if not os.path.exists(lnk):
        os.symlink('/home/www/fmaussion', lnk)
    os.makedirs(OUT, exist_ok=True)

    rgidf = gpd.read_file(utils.get_rgi_region_file('11', version='62'))
    rgidf = rgidf.loc[rgidf.O2Region == '1']
    groups = groups_table()
    print(f'{len(rgidf)} glaciers, {len(groups)} LIA groups', flush=True)
    rgidf['bundle'] = rgidf.RGIId.str[:12]
    only = os.environ.get('GEOM_BUNDLES', '').split()
    for b, df in rgidf.groupby('bundle'):
        if only and b[-3:] not in only:
            continue
        fo = f'{OUT}/geometry_{b[-3:]}.pkl'
        if os.path.exists(fo):
            continue
        gdirs = workflow.init_glacier_directories(df, from_prepro_level=5,
                                                  prepro_base_url=URL,
                                                  prepro_rgi_version='62',
                                                  prepro_border=240)
        res = workflow.execute_entity_task(extract, gdirs, groups=groups)
        res = [r for r in res if r is not None]
        with open(fo, 'wb') as f:
            pickle.dump(res, f)
        shutil.rmtree(f'{TMP}/per_glacier', ignore_errors=True)
        print(f'{b}: {len(res)}/{len(df)} glaciers, '
              f'{sum("obs" in r for r in res)} groups', flush=True)

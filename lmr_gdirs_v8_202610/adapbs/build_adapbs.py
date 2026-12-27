"""One chunk of an L4 "AdaPBS calibration" delta level on top of a v8 experiment's L3.

The L3 holds the static calibration (informed three-step, LAPrec precip).
This level replaces it with the transient AdaPBS calibration of melt_f,
prcp_fac and temp_bias (adapbs/laptop/calib_aletsch.py: 1500 -> 2025 runs
matched to Hugonnet 2000-2020, the RGI area and the inversion volume), as an
OGGM incremental delta (#1951). Layered on L1-L3 it gives a full gdir:

- settings.yml: melt_f, prcp_fac, temp_bias = the top-weighted AdaPBS
  particle (one consistent set, not the marginal medians), plus
  adapbs_* metadata: status, weight and Neff, the particle's misfits (z, in
  units of the calibration's target sigma), the static values it replaced.
  Glaciers without a usable calibration keep the static values
  (adapbs_status: fallback_static).
- adapbs_particles.nc: the whole calibration (every particle, its weight,
  predictions and annual area / volume / length from 1800), for later
  reweighting or sensitivity runs without recalibrating.

Environment (set by run_adapbs_slurm.sh):
AB_GDIR_URL       base url of the v8 experiment (.../exps/<exp>/): the parent L3
AB_PARAMS_FILE    the experiment's params.cfg
AB_BORDER
AB_CHUNK_IDX, AB_CHUNK_SIZE (100: chunks must line up with the tar bundles)
AB_CALIB_DIR      the AdaPBS output folder (adapbs/out_<tag>/)
AB_CALIB_TAG      its tag (<RGI>_<tag>.nc)
AB_TEST_IDS       optional: only these glaciers
OGGM_WORKDIR, OGGM_OUTDIR

Output in $OGGM_OUTDIR: RGI62/b_<border>/L4/RGI60-11/RGI60-11.0##.tar and
summary/adapbs_params_chunk###.csv.
"""
import os
import json
import shutil
import logging

import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr

import oggm.cfg as cfg
from oggm import utils, workflow

E = os.environ
GDIR_URL = E['AB_GDIR_URL']
BORDER = int(E['AB_BORDER'])
CHUNK_IDX = int(E['AB_CHUNK_IDX'])
CHUNK_SIZE = int(E['AB_CHUNK_SIZE'])
CALIB_DIR = E['AB_CALIB_DIR']
TAG = E['AB_CALIB_TAG']
TEST_IDS = E.get('AB_TEST_IDS', '').split()
RGI_REG = '11'
LABEL, PARENT = 'L4', 'L3'
PARAMS = ['melt_f', 'prcp_fac', 'temp_bias']
PARTICLE_FILE = 'adapbs_particles.nc'

log = logging.getLogger(__name__)


def select(rid):
    """The top-weighted particle of a glacier's calibration, or None."""
    f = os.path.join(CALIB_DIR, f'{rid}_{TAG}.nc')
    if not os.path.exists(f):
        return None, 'fallback_static: no calibration file'
    with xr.open_dataset(f) as ds:
        ds = ds.load()
    w = np.nan_to_num(ds.weight.values)
    ok = (ds.error.values == '') & np.all(np.isfinite(ds.pred.values), axis=1)
    if not np.any(ok & (w > 0)):
        return None, 'fallback_static: no valid weighted particle'
    w = np.where(ok, w, 0.)
    i = int(np.argmax(w))
    z = (ds.pred.values[i] - ds.obs.values) / ds.obs_err.values
    out = {p: float(ds[p].values[i]) for p in PARAMS}
    meta = {'adapbs_status': 'top_particle',
            'adapbs_run': TAG,
            'adapbs_particle': i,
            'adapbs_weight': float(w[i] / w.sum()),
            'adapbs_neff': float(ds.adapbs_neff.values[-1]),
            'adapbs_n_runs': int(len(w)),
            'adapbs_z_dmdtda': float(z[0]),
            'adapbs_z_area': float(z[1]),
            'adapbs_z_volume': float(z[2])}
    for p, v in json.loads(ds.attrs['static']).items():
        meta[f'adapbs_static_{p}'] = float(v)
    return (out, meta, f), 'top_particle'


if __name__ == '__main__':
    cfg.initialize(file=E['AB_PARAMS_FILE'], logging_level='WORKFLOW')
    cfg.PARAMS['border'] = BORDER
    cfg.PARAMS['use_multiprocessing'] = False
    cfg.PARAMS['continue_on_error'] = True
    cfg.PATHS['working_dir'] = E['OGGM_WORKDIR']
    out_dir = E['OGGM_OUTDIR']
    utils.mkdir(out_dir)

    rgidf = gpd.read_file(utils.get_rgi_region_file(RGI_REG, version='62'))
    rgidf = workflow.get_rgi_chunk(rgidf, CHUNK_IDX, chunk_size=CHUNK_SIZE)
    rgidf = rgidf.loc[rgidf.O2Region == '1']    # Alps only
    if TEST_IDS:
        rgidf = rgidf.loc[rgidf.RGIId.isin(TEST_IDS)]
    if len(rgidf) == 0:
        log.workflow(f'Chunk {CHUNK_IDX} is empty, nothing to do.')
        raise SystemExit(0)
    log.workflow(f'Chunk {CHUNK_IDX}: {len(rgidf)} glaciers, calibration {CALIB_DIR} '
                 f'({TAG}), border {BORDER}, parent {GDIR_URL}')

    gdirs = workflow.init_glacier_directories(rgidf, from_prepro_level=3,
                                              prepro_base_url=GDIR_URL,
                                              prepro_rgi_version='62',
                                              prepro_border=BORDER)
    # What L4 is a delta against: the layered L1-L3 as read
    states = {gd.rgi_id: utils.snapshot_gdir_state(gd.dir) for gd in gdirs}

    rows = []
    for gd in gdirs:
        if not os.path.exists(os.path.join(gd.dir, 'model_flowlines.npz')):
            rows.append({'rgi_id': gd.rgi_id, 'adapbs_status': 'no_gdir (failed at L3)'})
            continue
        sel, status = select(gd.rgi_id)
        row = {'rgi_id': gd.rgi_id, 'rgi_area_km2': gd.rgi_area_km2}
        for p in PARAMS:
            row[f'{p}_static'] = float(gd.settings[p])
        if sel is None:
            gd.settings['adapbs_status'] = status
            row['adapbs_status'] = status
            for p in PARAMS:
                row[p] = row[f'{p}_static']
        else:
            vals, meta, f = sel
            for p, v in vals.items():
                gd.settings[p] = v
            for k, v in meta.items():
                gd.settings[k] = v
            shutil.copyfile(f, os.path.join(gd.dir, PARTICLE_FILE))
            row.update(vals)
            row.update(meta)
        rows.append(row)
    S = pd.DataFrame(rows).set_index('rgi_id')
    n_top = int((S.adapbs_status == 'top_particle').sum())
    log.workflow(f'Chunk {CHUNK_IDX}: AdaPBS parameters in {n_top} of {len(gdirs)} gdirs; '
                 f'statuses: {S.adapbs_status.value_counts().to_dict()}')
    sdir = os.path.join(out_dir, 'summary')
    utils.mkdir(sdir)
    S.to_csv(os.path.join(sdir, f'adapbs_params_chunk{CHUNK_IDX:03d}.csv'))

    # The delta level: manifest + tar of what changed only
    entries = []
    for gd in gdirs:
        _, changed = utils.write_level_manifest(gd, label=LABEL,
                                                prev_state=states[gd.rgi_id],
                                                parent=PARENT,
                                                parent_base_url=GDIR_URL,
                                                border=BORDER, rgi_version='62')
        entries.append((gd, {'include': changed}))
    level_dir = os.path.join(out_dir, 'RGI62', f'b_{BORDER:03d}', LABEL)
    workflow.execute_entity_task(utils.gdir_to_tar, entries, delete=False,
                                 base_dir=level_dir)
    utils.base_dir_to_tar(level_dir)
    log.workflow(f'Chunk {CHUNK_IDX}: L4 written to {level_dir}')

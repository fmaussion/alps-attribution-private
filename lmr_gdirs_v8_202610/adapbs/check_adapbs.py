"""Check an AdaPBS L4 tree: read it back as full gdirs and rerun the selected set.

Reads the L4 through the normal OGGM path (init_glacier_directories at
level 4, which layers L1-L4) and, for each test glacier:
1. settings.yml holds the top-weighted particle of adapbs_particles.nc;
2. a run 1500 -> 2025 with the gdir's own settings (nothing passed by hand)
   == that particle's run as stored by the calibration (volume, area,
   length from 1800; float32 in the file, so rtol 1e-5).

Environment: as build_adapbs.py (AB_*), plus AB_TREE_URL (the tree to read).
Exits non-zero if a check fails.
"""
import glob
import os
import sys

import numpy as np
import xarray as xr

import oggm.cfg as cfg
from oggm import workflow, tasks

E = os.environ
BORDER = int(E['AB_BORDER'])
IDS = E['AB_TEST_IDS'].split()
YS = 1500
RTOL = 1e-5
PARAMS = ['melt_f', 'prcp_fac', 'temp_bias']

cfg.initialize(file=E['AB_PARAMS_FILE'], logging_level='WORKFLOW')
cfg.PARAMS['border'] = BORDER
cfg.PARAMS['use_multiprocessing'] = False
cfg.PARAMS['continue_on_error'] = False
# As the calibration runs (adapbs/aletsch_forward.py)
cfg.PARAMS['store_diagnostic_variables'] = ['volume', 'volume_bsl', 'area',
                                            'area_min_h', 'length', 'mass']
cfg.PARAMS['min_ice_thick_for_area'] = 2.
cfg.PARAMS['min_ice_thick_for_length'] = 2.
cfg.PATHS['working_dir'] = os.path.join(E['OGGM_WORKDIR'], 'check')

gdirs = workflow.init_glacier_directories(IDS, from_prepro_level=4,
                                          prepro_base_url=E['AB_TREE_URL'],
                                          prepro_rgi_version='62',
                                          prepro_border=BORDER)
print('Layered manifests:', sorted(os.path.basename(f) for f in
                                   glob.glob(os.path.join(gdirs[0].dir, '*.manifest.json'))))
fails = []


def check(name, good, msg=''):
    print(f'  {name:45s} {msg} {"OK" if good else "FAIL"}')
    if not good:
        fails.append(name)


for gd in gdirs:
    s = gd.settings
    status = s['adapbs_status'] if 'adapbs_status' in s else None
    print(f'{gd.rgi_id}: status {status}, ' +
          ', '.join(f'{p} {float(s[p]):.4f}' for p in PARAMS))
    if status != 'top_particle':
        check(f'{gd.rgi_id} calibrated', False, f'status {status}')
        continue
    fp = os.path.join(gd.dir, 'adapbs_particles.nc')
    check(f'{gd.rgi_id} particle file present', os.path.exists(fp))
    with xr.open_dataset(fp) as ds:
        ds = ds.load()
    i = int(s['adapbs_particle'])
    check(f'{gd.rgi_id} particle = argmax weight',
          i == int(np.nanargmax(np.where(ds.error.values == '', ds.weight.values, 0))))
    for p in PARAMS:
        check(f'{gd.rgi_id} {p} = particle', float(s[p]) == float(ds[p].values[i]))
    tasks.run_from_climate_data(gd, ys=YS, climate_filename='climate_historical',
                                output_filesuffix='_check')
    with xr.open_dataset(gd.get_filepath('model_diagnostics', filesuffix='_check')) as d:
        d = d.load()
    d['time'] = d.time.astype(int)
    yrs = ds.time.values
    for v, dv, f in [('volume_km3', 'volume_m3', 1e-9), ('area_km2', 'area_m2', 1e-6),
                     ('length_m', 'length_m', 1.)]:
        a = d[dv].sel(time=yrs).values * f
        b = ds[v].values[i].astype(float)
        ok = np.isfinite(b)
        rel = np.nanmax(np.abs(a[ok] - b[ok]) / np.maximum(np.abs(b[ok]), 1e-6))
        check(f'{gd.rgi_id} rerun {v} = stored run', rel < RTOL, f'max rel diff {rel:.1e}')

print('FAILED:', fails if fails else 'none')
sys.exit(1 if fails else 0)

"""Check an L5 HIST tree: read it back and restart from a stored year.

Per member, against the round5 ensemble HIST run (output_ens/<ENS>/):
1. the L5 run (compiled, runs/) == the ensemble HIST, 1850 to the end;
2. the stored yearly geometry (model_geometry_hist_ens###.nc, read with
   FileModel) gives the same volume as the run diagnostics;
3. a restart from the stored geometry in RESTART_YR (as a committed-loss
   run would start) with the HIST climate == the run, RESTART_YR to the end.

Environment: as build_hist.py, plus ST_STATES_URL (the L5 tree to read),
ST_CHECK_DIR (its runs/ folder is read), ST_ENS_DIR. Exits non-zero if a
check fails.
"""
import glob
import os
import sys

import numpy as np
import xarray as xr

import oggm.cfg as cfg
from oggm import utils, workflow, tasks
from oggm.core.flowline import FileModel

E = os.environ
BORDER = int(E['ST_BORDER'])
YS = int(E['ST_YS'])
MEMBERS = [int(m) for m in E['ST_MEMBERS'].split()]
IDS = E['ST_TEST_IDS'].split()
RUNS = os.path.join(os.path.dirname(E['ST_CHECK_DIR']), 'runs')
RESTART_YR = 2000
RTOL = 1e-5

cfg.initialize(file=E['ST_PARAMS_FILE'], logging_level='WORKFLOW')
cfg.PARAMS['border'] = BORDER
cfg.PARAMS['use_multiprocessing'] = True
cfg.PARAMS['continue_on_error'] = False
cfg.PARAMS['store_diagnostic_variables'] = ['volume', 'volume_bsl', 'area',
                                            'area_min_h', 'length']
cfg.PARAMS['min_ice_thick_for_area'] = 2.
cfg.PARAMS['min_ice_thick_for_length'] = 2.
cfg.PATHS['working_dir'] = os.path.join(E['OGGM_WORKDIR'], 'check')
workflow.init_mp_pool(True)

gdirs = workflow.init_glacier_directories(IDS, from_prepro_level=5,
                                          prepro_base_url=E['ST_STATES_URL'],
                                          prepro_rgi_version='62',
                                          prepro_border=BORDER)
gd = gdirs[0]
print('Layered manifests:', sorted(os.path.basename(f) for f in
                                   glob.glob(os.path.join(gd.dir, '*.manifest.json'))))
for g in gdirs:
    sz = [os.path.getsize(g.get_filepath('model_geometry', filesuffix=f'_hist_ens{m:03d}'))
          for m in MEMBERS]
    print(f'{g.rgi_id}: model_geometry {np.mean(sz) / 1e3:.0f} kB per member')

fails = []


def compare(name, a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ok = np.isfinite(b)
    d = np.nanmax(np.abs(a[ok] - b[ok]) / np.maximum(np.abs(b[ok]), 1.))
    good = d < RTOL
    print(f'  {name:45s} max rel diff {d:.2e}  {"OK" if good else "FAIL"}')
    if not good:
        fails.append(name)


for m in MEMBERS:
    tag = f'ens{m:03d}'
    print(tag)
    ens = xr.open_dataset(f'{E["ST_ENS_DIR"]}/lmr_mira_hist_{tag}_reg11.nc').sel(rgi_id=IDS)
    run = xr.concat([xr.open_dataset(f) for f in sorted(
        glob.glob(f'{RUNS}/hist_{tag}_reg11_chunk*.nc'))], 'rgi_id').sel(rgi_id=IDS)
    t = run.time.values
    print(f'  run years {int(t[0])}-{int(t[-1])}')
    compare('L5 run == ensemble HIST', run.volume, ens.volume.sel(time=t))

    yrs = [YS, 1900, 1950, RESTART_YR, int(t[-1])]
    vols = []
    for g in gdirs:
        fm = FileModel(g.get_filepath('model_geometry', filesuffix=f'_hist_{tag}'))
        row = []
        for y in yrs:
            fm.run_until(y)
            row.append(fm.volume_m3)
        vols.append(row)
    compare('stored geometry == run volume', np.array(vols).T,
            run.volume.sel(time=yrs).values)

    rid = f'_restart{RESTART_YR}_{tag}'
    workflow.execute_entity_task(tasks.run_from_climate_data, gdirs,
                                 init_model_filesuffix=f'_hist_{tag}',
                                 init_model_yr=RESTART_YR, ys=RESTART_YR,
                                 climate_input_filesuffix=f'_hist_{tag}',
                                 output_filesuffix=rid)
    rs = utils.compile_run_output(gdirs, input_filesuffix=rid)
    compare(f'restart from {RESTART_YR} geometry == run', rs.volume,
            run.volume.sel(time=rs.time.values))

if fails:
    print('FAILED:', fails)
    sys.exit(1)
print('ALL CHECKS OK')

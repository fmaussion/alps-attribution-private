"""Check an L4 state tree: read it back as full gdirs and restart from 1850.

Reads the L4 through the normal OGGM path (init_glacier_directories at
level 4, which layers L1-L4) and, per member, checks against the round5
ensemble (output_ens/<ENS>/):
1. the state run's volume at 1850 == the ensemble volume at 1850;
2. NAT twin: restart from the state with the member's own NAT climate
   == the ensemble NAT run of that member, 1850 to its end;
3. HIST: restart with the HIST climate stored in the gdir == the ensemble
   HIST run, 1850-2020;
plus one cross run (state of the first member, NAT climate of the second)
to show that the permutation runs.

Environment: as build_states.py (ST_*), plus ST_STATES_URL (the tree to
read), ST_CHECK_DIR (the check/ folder of the build), ST_ENS_DIR,
ST_NAT_T_URL. Exits non-zero if a check fails.
"""
import glob
import os
import sys
import logging

import numpy as np
import xarray as xr

import oggm.cfg as cfg
from oggm import utils, workflow, tasks

import lmr_forcing

E = os.environ
BORDER = int(E['ST_BORDER'])
YE = int(E['ST_YE'])
MEMBERS = [int(m) for m in E['ST_MEMBERS'].split()]
IDS = E['ST_TEST_IDS'].split()
ENS_DIR = E['ST_ENS_DIR']
RTOL = 1e-5

log = logging.getLogger(__name__)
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

gdirs = workflow.init_glacier_directories(IDS, from_prepro_level=4,
                                          prepro_base_url=E['ST_STATES_URL'],
                                          prepro_rgi_version='62',
                                          prepro_border=BORDER)
gd = gdirs[0]
print('Layered manifests:', sorted(os.path.basename(f) for f in
                                   glob.glob(os.path.join(gd.dir, '*.manifest.json'))))
print('Files in', gd.rgi_id, ':', sorted(os.listdir(gd.dir)))

fails = []


def compare(name, a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ok = np.isfinite(b)
    d = np.nanmax(np.abs(a[ok] - b[ok]) / np.maximum(np.abs(b[ok]), 1.))
    good = d < RTOL
    print(f'  {name:40s} max rel diff {d:.2e}  {"OK" if good else "FAIL"}')
    if not good:
        fails.append(name)


def run(member_state, kind, member_clim, ye=None):
    """Restart from a state; returns the compiled output."""
    sfx = f'_{kind}_ens{member_clim:03d}'
    if kind == 'nat':
        workflow.execute_entity_task(lmr_forcing.process_mira_data, gdirs,
                                     ens_member=member_clim, server=E['ST_P_URL'],
                                     temp_var='tp_nat_monthly',
                                     temp_server=E['ST_NAT_T_URL'],
                                     output_filesuffix=sfx)
    rid = f'_from{member_state:03d}{sfx}'
    workflow.execute_entity_task(tasks.run_from_climate_data, gdirs, ys=YE, ye=ye,
                                 climate_input_filesuffix=sfx,
                                 model_flowlines_filesuffix=f'_ens{member_state:03d}_{YE}',
                                 output_filesuffix=rid)
    return utils.compile_run_output(gdirs, input_filesuffix=rid)


for m in MEMBERS:
    print(f'ens{m:03d}')
    ens_nat = xr.open_dataset(f'{ENS_DIR}/lmr_mira_nat_ens{m:03d}_reg11.nc').sel(rgi_id=IDS)
    ens_hist = xr.open_dataset(f'{ENS_DIR}/lmr_mira_hist_ens{m:03d}_reg11.nc').sel(rgi_id=IDS)
    st = xr.concat([xr.open_dataset(f) for f in sorted(glob.glob(
        f'{E["ST_CHECK_DIR"]}/state{YE}_ens{m:03d}_reg11_chunk*.nc'))],
        'rgi_id').sel(rgi_id=IDS)
    compare('state run, volume 1000-1850', st.volume.sel(time=slice(1000, YE)),
            ens_hist.volume.sel(time=slice(1000, YE)))
    nat = run(m, 'nat', m)
    t = nat.time.values
    compare('restart + own NAT climate', nat.volume,
            ens_nat.volume.sel(time=t))
    hist = run(m, "hist", m)
    compare('restart + HIST climate, 1850-end', hist.volume,
            ens_hist.volume.sel(time=hist.time.values))

a, b = MEMBERS[0], MEMBERS[1]
x = run(a, 'nat', b)
v = x.volume.sum('rgi_id')
print(f'Cross run: state ens{a:03d} + NAT ens{b:03d}: volume (km3) 1850 '
      f'{float(v.sel(time=YE)) * 1e-9:.3f}, end {float(v.isel(time=-1)) * 1e-9:.3f}')

if fails:
    print('FAILED:', fails)
    sys.exit(1)
print('ALL CHECKS OK')

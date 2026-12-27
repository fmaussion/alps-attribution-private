"""One chunk of an L4 "1850 state" delta level on top of a v7 experiment's L3.

For the NAT permutation experiment (CLAUDE.md, 2026-10-26): each member's
glaciers in 1850 are restarted with all 197 NAT climates. This level holds
what those runs need, as a delta on the L3 of the v7 experiment (OGGM's
incremental gdirs, #1951). Layered on L1-L3 it gives a full gdir:

- settings.yml: melt_f = the round5 dynamic calibration (where there is
  one; the others keep their static melt_f, as in the round5 ensemble).
- climate_historical_hist_ens###.nc, per member: the member's HIST climate
  (its own T and P before 1850; from 1850 the shared T strand and ens148's
  P), exactly as in the round5 ensemble (run_ens.py).
- model_flowlines_ens###_1850.npz, per member: the glacier at the start of
  1850, after a run from ST_YS (1000, as the ensemble) with that climate.
  Restart with
      run_from_climate_data(gdir, ys=1850, model_flowlines_filesuffix='_ens041_1850', ...)
  Before 1850 HIST == NAT for every member, so this is also the NAT state.

The diagnostics of the runs to 1850 are compiled outside the gdirs
(check/<member>/), for checking against the ensemble. Glaciers whose run
fails (e.g. domain exit) get no state file for that member.

Environment (set by run_states_slurm.sh):
ST_GDIR_URL       base url of the v7 experiment (.../exps/<exp>/): the parent L3
ST_PARAMS_FILE    the experiment's params.cfg
ST_BORDER
ST_CHUNK_IDX, ST_CHUNK_SIZE (100: chunks must line up with the tar bundles)
ST_YS, ST_YE      run from ST_YS, state at the start of ST_YE
ST_MELT_F_CSV     dyn_calib_reg11.csv of the round5 calibration
ST_MEMBERS        e.g. "123 023 117 054 178 010 041"
ST_HIST_T_URL, ST_P_URL, ST_P_SHARED, ST_P_FROM   the HIST forcing (as run_ens.py)
OGGM_WORKDIR, OGGM_OUTDIR

Output in $OGGM_OUTDIR: RGI62/b_<border>/L4/RGI60-11/RGI60-11.0##.tar and
check/state<YE>_ens###_reg11_chunk###.nc.
"""
import os
import logging

import geopandas as gpd
import numpy as np
import pandas as pd

import oggm.cfg as cfg
from oggm import utils, workflow, entity_task
from oggm.core import flowline

import lmr_forcing

GDIR_URL = os.environ['ST_GDIR_URL']
PARAMS_FILE = os.environ['ST_PARAMS_FILE']
BORDER = int(os.environ['ST_BORDER'])
CHUNK_IDX = int(os.environ['ST_CHUNK_IDX'])
CHUNK_SIZE = int(os.environ['ST_CHUNK_SIZE'])
YS = int(os.environ['ST_YS'])
YE = int(os.environ['ST_YE'])
MELT_F_CSV = os.environ['ST_MELT_F_CSV']
MEMBERS = [int(m) for m in os.environ['ST_MEMBERS'].split()]
HIST_T_URL = os.environ['ST_HIST_T_URL']
P_URL = os.environ['ST_P_URL']
P_SHARED = int(os.environ['ST_P_SHARED'])
P_FROM = int(os.environ['ST_P_FROM'])
TEST_IDS = os.environ.get('ST_TEST_IDS', '').split()
RGI_REG = '11'
LABEL, PARENT = 'L4', 'L3'

log = logging.getLogger(__name__)


@entity_task(log, writes=['model_flowlines'])
def run_to_state(gdir, member=None, ys=None, ye=None):
    """Run ys -> ye with the member's climate, store the flowlines at ye."""
    m = f'ens{member:03d}'
    model = flowline.run_from_climate_data(gdir, ys=ys, ye=ye,
                                           climate_input_filesuffix=f'_hist_{m}',
                                           output_filesuffix=f'_state{ye}_{m}',
                                           store_model_geometry=False,
                                           store_fl_diagnostics=False)
    if model is None:
        # run_from_climate_data caught its own error (continue_on_error)
        raise RuntimeError(f'run to {ye} failed for {m}')
    assert int(model.yr) == ye, model.yr
    gdir.write_store(model.fls, 'model_flowlines', filesuffix=f'_{m}_{ye}')


if __name__ == '__main__':
    cfg.initialize(file=PARAMS_FILE, logging_level='WORKFLOW')
    cfg.PARAMS['border'] = BORDER
    cfg.PARAMS['use_multiprocessing'] = True
    cfg.PARAMS['continue_on_error'] = True
    # As the round5 ensemble (run_ens.py)
    cfg.PARAMS['store_diagnostic_variables'] = ['volume', 'volume_bsl', 'area',
                                                'area_min_h', 'length']
    cfg.PARAMS['min_ice_thick_for_area'] = 2.
    cfg.PARAMS['min_ice_thick_for_length'] = 2.
    cfg.PATHS['working_dir'] = os.environ['OGGM_WORKDIR']
    out_dir = os.environ['OGGM_OUTDIR']
    utils.mkdir(out_dir)
    workflow.init_mp_pool(True)

    rgidf = gpd.read_file(utils.get_rgi_region_file(RGI_REG, version='62'))
    rgidf = workflow.get_rgi_chunk(rgidf, CHUNK_IDX, chunk_size=CHUNK_SIZE)
    rgidf = rgidf.loc[rgidf.O2Region == '1']    # Alps only, as round5
    if TEST_IDS:
        rgidf = rgidf.loc[rgidf.RGIId.isin(TEST_IDS)]
    if len(rgidf) == 0:
        log.workflow(f'Chunk {CHUNK_IDX} is empty, nothing to do.')
        raise SystemExit(0)
    log.workflow(f'Chunk {CHUNK_IDX}: {len(rgidf)} glaciers, members {MEMBERS}, '
                 f'state at {YE} from {YS}, border {BORDER}, parent {GDIR_URL}')

    gdirs = workflow.init_glacier_directories(rgidf, from_prepro_level=3,
                                              prepro_base_url=GDIR_URL,
                                              prepro_rgi_version='62',
                                              prepro_border=BORDER)
    # What L4 is a delta against: the layered L1-L3 as read
    states = {gd.rgi_id: utils.snapshot_gdir_state(gd.dir) for gd in gdirs}

    # The dynamically calibrated melt_f (written to settings.yml from this
    # process, before any worker reads the settings)
    mf = pd.read_csv(MELT_F_CSV, index_col=0, low_memory=False)
    mf = mf['melt_f_dynamic_calibration']
    n = 0
    for gd in gdirs:
        v = mf.get(gd.rgi_id, np.nan)
        if np.isfinite(v):
            gd.settings['melt_f'] = float(v)
            n += 1
    log.workflow(f'Dynamically calibrated melt_f in {n} of {len(gdirs)} gdirs')

    for member in MEMBERS:
        m = f'ens{member:03d}'
        workflow.execute_entity_task(lmr_forcing.process_mira_data, gdirs,
                                     ens_member=member, server=P_URL,
                                     temp_var='tp_monthly', temp_server=HIST_T_URL,
                                     prcp_shared_member=P_SHARED,
                                     prcp_shared_from=P_FROM,
                                     output_filesuffix=f'_hist_{m}')
        workflow.execute_entity_task(run_to_state, gdirs, member=member,
                                     ys=YS, ye=YE)
        run_id = f'_state{YE}_{m}'
        chk = os.path.join(out_dir, 'check')
        utils.mkdir(chk)
        utils.compile_run_output(gdirs, input_filesuffix=run_id,
                                 path=os.path.join(chk, f'state{YE}_{m}_reg{RGI_REG}'
                                                   f'_chunk{CHUNK_IDX:03d}.nc'))
        # The run diagnostics stay out of the gdirs
        for gd in gdirs:
            fp = gd.get_filepath('model_diagnostics', filesuffix=run_id)
            if os.path.exists(fp):
                os.remove(fp)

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

    # Summary of this chunk
    ok = {f'ens{m:03d}': sum(os.path.exists(gd.get_store_filepath(
        'model_flowlines', filesuffix=f'_ens{m:03d}_{YE}')) for gd in gdirs)
        for m in MEMBERS}
    log.workflow(f'Chunk {CHUNK_IDX}: states written per member (of {len(gdirs)}): {ok}')

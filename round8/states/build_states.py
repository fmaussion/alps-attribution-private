"""Round 8 copy (forcing8.process_lmr_hist: LMR member < 1850 + the single HIST).

One chunk of an L5 "1850 states + HIST from the states" delta level on the AdaPBS L4.

For the conditional attribution (round 7): each state's 1850 glaciers are restarted with
every NAT climate (round7/perm/). This level holds what those runs need, as an OGGM
incremental delta on the AdaPBS L4 tree (lmr_gdirs_v8_202610/adapbs/<tree>, whose
settings.yml already holds the transient calibration). Per state member ###:

- climate_historical_hist_ens###.nc: the member's HIST climate, as the round 7 ensemble
  (round7/run_ens.py): BE_on_all temperature strand and the LAPrec HIST precipitation of
  data/unstacked/lmr_BE_on_all_laprec_v20261031/ (own resampled years < 1850).
- model_flowlines_ens###_1850.npz: the glaciers at the start of 1850, after a run from
  ST_YS (1500, as the round 7 ensemble). HIST == NAT before 1850, so it is also the state
  of the member's NAT twin. Restart with
      run_from_climate_data(gdir, ys=1850, model_flowlines_filesuffix='_ens118_1850', ...)
- model_geometry_hist_ens###.nc: the HIST run 1850 -> end from that state, yearly
  geometry (for committed-loss runs: init_model_filesuffix='_hist_ens###', init_model_yr=Y).
  Its diagnostics are compiled outside the gdirs, in runs/hist_ens###_reg11_chunk###.nc
  (the HIST side of the permutation runs: the same restart). The runs to 1850 go to
  check/state1850_ens###_reg11_chunk###.nc.

Environment (set by run_states_slurm.sh):
ST_PARENT_URL     the AdaPBS L4 tree; ST_PARAMS_FILE, ST_BORDER (the v8 experiment's)
ST_CHUNK_IDX, ST_CHUNK_SIZE (100: chunks line up with the tar bundles)
ST_YS, ST_YE      run from ST_YS, state at the start of ST_YE (1850)
ST_MEMBERS        e.g. "023 007 083 169 118"
ST_HIST_URL       the LAPrec HIST forcing server (T strand symlinks + P, elev)
ST_TEST_IDS       optional
OGGM_WORKDIR, OGGM_OUTDIR
"""
import os
import logging

import geopandas as gpd

import oggm.cfg as cfg
from oggm import utils, workflow, tasks, entity_task
from oggm.core import flowline

import forcing8

E = os.environ
PARENT_URL = E['ST_PARENT_URL']
BORDER = int(E['ST_BORDER'])
CHUNK_IDX = int(E['ST_CHUNK_IDX'])
CHUNK_SIZE = int(E['ST_CHUNK_SIZE'])
YS, YE = int(E['ST_YS']), int(E['ST_YE'])
MEMBERS = [int(m) for m in E['ST_MEMBERS'].split()]
LMR_URL = E['ST_LMR_URL']
HIST_URL = E['ST_HIST8_URL']
TEST_IDS = E.get('ST_TEST_IDS', '').split()
RGI_REG = '11'
LABEL, PARENT = 'L5', 'L4'

log = logging.getLogger(__name__)


@entity_task(log, writes=['model_flowlines'])
def run_to_state(gdir, member=None, ys=None, ye=None):
    """Run ys -> ye with the member's HIST climate, store the flowlines at ye."""
    m = f'ens{member:03d}'
    model = flowline.run_from_climate_data(gdir, ys=ys, ye=ye,
                                           climate_input_filesuffix=f'_hist_{m}',
                                           output_filesuffix=f'_state{ye}_{m}',
                                           store_model_geometry=False,
                                           store_fl_diagnostics=False)
    if model is None:
        raise RuntimeError(f'run to {ye} failed for {m}')
    assert int(model.yr) == ye, model.yr
    gdir.write_store(model.fls, 'model_flowlines', filesuffix=f'_{m}_{ye}')


if __name__ == '__main__':
    cfg.initialize(file=E['ST_PARAMS_FILE'], logging_level='WORKFLOW')
    cfg.PARAMS['border'] = BORDER
    cfg.PARAMS['use_multiprocessing'] = True
    cfg.PARAMS['continue_on_error'] = True
    # As the round 7 ensemble (round7/run_ens.py)
    cfg.PARAMS['store_diagnostic_variables'] = ['volume', 'volume_bsl', 'area',
                                                'area_min_h', 'length']
    cfg.PARAMS['min_ice_thick_for_area'] = 2.
    cfg.PARAMS['min_ice_thick_for_length'] = 2.
    cfg.PATHS['working_dir'] = E['OGGM_WORKDIR']
    out_dir = E['OGGM_OUTDIR']
    utils.mkdir(out_dir)
    workflow.init_mp_pool(True)

    rgidf = gpd.read_file(utils.get_rgi_region_file(RGI_REG, version='62'))
    rgidf = workflow.get_rgi_chunk(rgidf, CHUNK_IDX, chunk_size=CHUNK_SIZE)
    rgidf = rgidf.loc[rgidf.O2Region == '1']
    if TEST_IDS:
        rgidf = rgidf.loc[rgidf.RGIId.isin(TEST_IDS)]
    if len(rgidf) == 0:
        log.workflow(f'Chunk {CHUNK_IDX} is empty, nothing to do.')
        raise SystemExit(0)
    log.workflow(f'Chunk {CHUNK_IDX}: {len(rgidf)} glaciers, members {MEMBERS}, state at '
                 f'{YE} from {YS}, then HIST {YE} -> end; parent {PARENT_URL}')

    gdirs = workflow.init_glacier_directories(rgidf, from_prepro_level=4,
                                              prepro_base_url=PARENT_URL,
                                              prepro_rgi_version='62',
                                              prepro_border=BORDER)
    states = {gd.rgi_id: utils.snapshot_gdir_state(gd.dir) for gd in gdirs}
    chk, runs = os.path.join(out_dir, 'check'), os.path.join(out_dir, 'runs')
    utils.mkdir(chk)
    utils.mkdir(runs)

    for member in MEMBERS:
        m = f'ens{member:03d}'
        workflow.execute_entity_task(forcing8.process_lmr_hist, gdirs, member=member,
                                     lmr_server=LMR_URL, hist_server=HIST_URL,
                                     output_filesuffix=f'_hist_{m}')
        # 1. to the 1850 state
        workflow.execute_entity_task(run_to_state, gdirs, member=member, ys=YS, ye=YE)
        rid = f'_state{YE}_{m}'
        utils.compile_run_output(gdirs, input_filesuffix=rid,
                                 path=os.path.join(chk, f'state{YE}_{m}_reg{RGI_REG}'
                                                   f'_chunk{CHUNK_IDX:03d}.nc'))
        # 2. HIST from the state, with geometry
        hid = f'_hist_{m}'
        workflow.execute_entity_task(tasks.run_from_climate_data, gdirs, ys=YE,
                                     climate_input_filesuffix=f'_hist_{m}',
                                     model_flowlines_filesuffix=f'_{m}_{YE}',
                                     output_filesuffix=hid,
                                     store_model_geometry=True,
                                     store_fl_diagnostics=False)
        utils.compile_run_output(gdirs, input_filesuffix=hid,
                                 path=os.path.join(runs, f'hist_{m}_reg{RGI_REG}'
                                                   f'_chunk{CHUNK_IDX:03d}.nc'))
        for gd in gdirs:      # the diagnostics are compiled; the geometry stays
            for f in [gd.get_filepath('model_diagnostics', filesuffix=rid),
                      gd.get_filepath('model_diagnostics', filesuffix=hid)]:
                if os.path.exists(f):
                    os.remove(f)

    entries = []
    for gd in gdirs:
        _, changed = utils.write_level_manifest(gd, label=LABEL,
                                                prev_state=states[gd.rgi_id],
                                                parent=PARENT,
                                                parent_base_url=PARENT_URL,
                                                border=BORDER, rgi_version='62')
        entries.append((gd, {'include': changed}))
    level_dir = os.path.join(out_dir, 'RGI62', f'b_{BORDER:03d}', LABEL)
    workflow.execute_entity_task(utils.gdir_to_tar, entries, delete=False,
                                 base_dir=level_dir)
    utils.base_dir_to_tar(level_dir)
    ok = {f'ens{m:03d}': sum(os.path.exists(gd.get_filepath(
        'model_geometry', filesuffix=f'_hist_ens{m:03d}')) for gd in gdirs) for m in MEMBERS}
    log.workflow(f'Chunk {CHUNK_IDX}: states + HIST geometries per member (of {len(gdirs)}): {ok}')

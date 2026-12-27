"""One chunk of an L5 "HIST trajectory" delta level on top of an L4 state tree.

For later committed-loss experiments (CLAUDE.md, 2026-10-26): each member's
HIST run from its 1850 state (L4) to the end of the forcing, keeping the
model geometry of every year. Layered on L1-L4 it gives a full gdir, from
which a committed-loss run can start in any year:

    run_from_climate_data(gdir, init_model_filesuffix='_hist_ens041',
                          init_model_yr=2020, ys=2020, ...)

Per member the delta holds model_geometry_hist_ens###.nc (yearly, 1850 to
the end of the HIST climate). The run uses the HIST climate and the dyn
melt_f stored in L4 and starts from model_flowlines_ens###_1850, exactly as
the permutation runs will. Its diagnostics are compiled outside the gdirs
(runs/hist_ens###_reg11_chunk###.nc).

Environment: ST_PARENT_URL (the L4 tree), ST_BORDER, ST_PARAMS_FILE,
ST_CHUNK_IDX, ST_CHUNK_SIZE, ST_YS (1850), ST_MEMBERS, ST_TEST_IDS (optional),
OGGM_WORKDIR, OGGM_OUTDIR.
Output in $OGGM_OUTDIR: RGI62/b_<border>/L5/RGI60-11/RGI60-11.0##.tar, runs/.
"""
import os
import logging

import geopandas as gpd

import oggm.cfg as cfg
from oggm import utils, workflow, tasks

PARENT_URL = os.environ['ST_PARENT_URL']
PARAMS_FILE = os.environ['ST_PARAMS_FILE']
BORDER = int(os.environ['ST_BORDER'])
CHUNK_IDX = int(os.environ['ST_CHUNK_IDX'])
CHUNK_SIZE = int(os.environ['ST_CHUNK_SIZE'])
YS = int(os.environ['ST_YS'])
MEMBERS = [int(m) for m in os.environ['ST_MEMBERS'].split()]
TEST_IDS = os.environ.get('ST_TEST_IDS', '').split()
RGI_REG = '11'
LABEL, PARENT = 'L5', 'L4'

log = logging.getLogger(__name__)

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
    rgidf = rgidf.loc[rgidf.O2Region == '1']
    if TEST_IDS:
        rgidf = rgidf.loc[rgidf.RGIId.isin(TEST_IDS)]
    if len(rgidf) == 0:
        log.workflow(f'Chunk {CHUNK_IDX} is empty, nothing to do.')
        raise SystemExit(0)
    log.workflow(f'Chunk {CHUNK_IDX}: {len(rgidf)} glaciers, members {MEMBERS}, '
                 f'HIST from {YS}, parent {PARENT_URL}')

    gdirs = workflow.init_glacier_directories(rgidf, from_prepro_level=4,
                                              prepro_base_url=PARENT_URL,
                                              prepro_rgi_version='62',
                                              prepro_border=BORDER)
    states = {gd.rgi_id: utils.snapshot_gdir_state(gd.dir) for gd in gdirs}

    runs = os.path.join(out_dir, 'runs')
    utils.mkdir(runs)
    for member in MEMBERS:
        m = f'ens{member:03d}'
        rid = f'_hist_{m}'
        workflow.execute_entity_task(tasks.run_from_climate_data, gdirs, ys=YS,
                                     climate_input_filesuffix=f'_hist_{m}',
                                     model_flowlines_filesuffix=f'_{m}_{YS}',
                                     output_filesuffix=rid,
                                     store_model_geometry=True,
                                     store_fl_diagnostics=False)
        utils.compile_run_output(gdirs, input_filesuffix=rid,
                                 path=os.path.join(runs, f'hist_{m}_reg{RGI_REG}'
                                                   f'_chunk{CHUNK_IDX:03d}.nc'))
        # The geometry stays in the gdirs, the diagnostics are compiled
        for gd in gdirs:
            fp = gd.get_filepath('model_diagnostics', filesuffix=rid)
            if os.path.exists(fp):
                os.remove(fp)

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
        'model_geometry', filesuffix=f'_hist_ens{m:03d}')) for gd in gdirs)
        for m in MEMBERS}
    log.workflow(f'Chunk {CHUNK_IDX}: HIST geometries per member (of {len(gdirs)}): {ok}')

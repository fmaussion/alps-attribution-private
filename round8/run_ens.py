"""One chunk x one batch of LMR members of a round 8 ensemble run.

Round 7's run_ens.py (AdaPBS round 2 L4 tree, nothing put back at run time) with the round 8
forcing (forcing8.process_lmr_hist): LMR member ### for years < 1850, then the single HIST
series. Runs from R8E_YS to the end of HIST. Do not run this directly - see
run_ens_slurm.sh and submit_ens.sh.

R8E_GDIR_URL, R8E_PARAMS_FILE, R8E_BORDER, R8E_CHUNK_IDX, R8E_CHUNK_SIZE, R8E_YS
R8E_MEMBERS        file with one LMR member number per line
R8E_BATCH, R8E_BATCH_SIZE
R8E_LMR_URL        server of the LMR members (ensemble/tp_monthly_ens###, p_monthly_ens###, elev.nc)
R8E_HIST_URL       server of the single HIST series (tp_monthly.nc, p_monthly.nc)
R8E_TEST_IDS       optional: only these glaciers
OGGM_WORKDIR, OGGM_OUTDIR

Output: $OGGM_OUTDIR/<run_id>/<run_id>_reg11_chunk###.nc, run_id = lmr_mira_hist_ens###
(round 7's names, so that round7/merge_ens.py and the round 7 tools read them).
"""
import os
import logging

import geopandas as gpd

import oggm.cfg as cfg
from oggm import utils, workflow, tasks

import forcing8

E = os.environ
GDIR_URL = E['R8E_GDIR_URL']
BORDER = int(E['R8E_BORDER'])
CHUNK_IDX = int(E['R8E_CHUNK_IDX'])
CHUNK_SIZE = int(E['R8E_CHUNK_SIZE'])
YS = int(E['R8E_YS'])
BATCH = int(E['R8E_BATCH'])
BATCH_SIZE = int(E['R8E_BATCH_SIZE'])
TEST_IDS = E.get('R8E_TEST_IDS', '').split()
RGI_REG = '11'

cfg.initialize(file=E['R8E_PARAMS_FILE'], logging_level='WORKFLOW')
cfg.PARAMS['border'] = BORDER
cfg.PATHS['working_dir'] = utils.mkdir(E['OGGM_WORKDIR'])
OUTPUT_DIR = utils.mkdir(E['OGGM_OUTDIR'])
cfg.PARAMS['use_multiprocessing'] = True
cfg.PARAMS['continue_on_error'] = not os.environ.get('R8E_TEST_IDS')
cfg.PARAMS['store_diagnostic_variables'] = ['volume', 'volume_bsl', 'area',
                                            'area_min_h', 'length']
cfg.PARAMS['min_ice_thick_for_area'] = 2.
cfg.PARAMS['min_ice_thick_for_length'] = 2.
workflow.init_mp_pool(True)
log = logging.getLogger(__name__)

with open(E['R8E_MEMBERS']) as f:
    members = [int(line) for line in f if line.strip()]
members = members[BATCH * BATCH_SIZE:(BATCH + 1) * BATCH_SIZE]
if not members:
    log.workflow(f'Batch {BATCH} is empty, nothing to do.')
    raise SystemExit(0)

rgidf = gpd.read_file(utils.get_rgi_region_file(RGI_REG, version='62'))
rgidf = workflow.get_rgi_chunk(rgidf, CHUNK_IDX, chunk_size=CHUNK_SIZE)
rgidf = rgidf.loc[rgidf.O2Region == '1']
if TEST_IDS:
    rgidf = rgidf.loc[rgidf.RGIId.isin(TEST_IDS)]
if len(rgidf) == 0:
    log.workflow(f'Chunk {CHUNK_IDX} is empty, nothing to do.')
    raise SystemExit(0)
log.workflow(f'Chunk {CHUNK_IDX}: {len(rgidf)} glaciers, batch {BATCH}: LMR '
             f'{members[0]:03d}-{members[-1]:03d} from {E["R8E_LMR_URL"]}, runs from {YS}')

gdirs = workflow.init_glacier_directories(rgidf, from_prepro_level=4,
                                          prepro_base_url=GDIR_URL,
                                          prepro_rgi_version='62',
                                          prepro_border=BORDER)

for num in members:
    run_id = f'lmr_mira_hist_ens{num:03d}'
    suffix = f'_lmr_ens{num:03d}'
    workflow.execute_entity_task(forcing8.process_lmr_hist, gdirs, member=num,
                                 lmr_server=E['R8E_LMR_URL'], hist_server=E['R8E_HIST_URL'],
                                 output_filesuffix=suffix)
    workflow.execute_entity_task(tasks.run_from_climate_data, gdirs,
                                 climate_filename='climate_historical',
                                 climate_input_filesuffix=suffix,
                                 output_filesuffix=run_id,
                                 return_value=False, ys=YS)
    out_dir = utils.mkdir(os.path.join(OUTPUT_DIR, run_id))
    utils.compile_run_output(gdirs, input_filesuffix=run_id,
                             path=os.path.join(out_dir, f'{run_id}_reg{RGI_REG}'
                                               f'_chunk{CHUNK_IDX:03d}.nc'))
    for gd in gdirs:
        for fn, fs in [('climate_historical', suffix), ('model_diagnostics', run_id),
                       ('model_geometry', run_id)]:
            fp = gd.get_filepath(fn, filesuffix=fs)
            if os.path.exists(fp):
                os.remove(fp)

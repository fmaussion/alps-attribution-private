# sweep: prcp_fac 2.5, melt_f prior 5, lambda 12; HIST ens010 with ens148 precip from 1850, border 240
source /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v7_202610/common.sh

GEOM_OPT=--elev-bands
START_URL=$URL_LAM12
START_LEVEL=2
INV_VOLUME=consensus
ENS_MEMBER=10
TEMP_ROUND=lmr_seas_fullsplit_oldBE_BE_on_all_p148
PRCP_ROUND=lmr_seas_fullsplit_oldBE_BE_on_all_p148
BORDER=240
JOB_TAG=v7_sw_pf2.5_mf5_lam12

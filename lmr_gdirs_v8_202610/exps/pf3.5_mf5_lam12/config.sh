# prcp_fac 3.5, melt_f prior 5, lambda 12, consensus, border 240 (as v7
# sw_pf3.5_mf5_lam12); HIST ens010 temperature, LAPrec-based precipitation
source /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v8_202610/common.sh

GEOM_OPT=--elev-bands
START_URL=$URL_LAM12
START_LEVEL=2
INV_VOLUME=consensus
ENS_MEMBER=10
BORDER=240
JOB_TAG=v8_pf3.5_mf5_lam12

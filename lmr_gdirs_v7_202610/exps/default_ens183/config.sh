# default_ens183: as default, but HIST ens183 (control: is the v7 mismatch only the forcing member?)
source /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v7_202610/common.sh

GEOM_OPT=--elev-bands
START_URL=$URL_LAM8
START_LEVEL=2
INV_VOLUME=consensus
ENS_MEMBER=183
JOB_TAG=v7_default_ens183

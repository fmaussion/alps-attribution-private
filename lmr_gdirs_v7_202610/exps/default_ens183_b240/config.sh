# default_ens183_b240: as default_ens183, but border 240 (test: do the domain exits stop?)
source /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v7_202610/common.sh

GEOM_OPT=--elev-bands
START_URL=$URL_LAM8
START_LEVEL=2
INV_VOLUME=consensus
ENS_MEMBER=183
BORDER=240
JOB_TAG=v7_default_ens183_b240

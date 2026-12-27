# default_ens148: as default, but HIST ens148 (precip-neutral median member, test before rebuilding all)
source /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v7_202610/common.sh

GEOM_OPT=--elev-bands
START_URL=$URL_LAM8
START_LEVEL=2
INV_VOLUME=consensus
ENS_MEMBER=148
JOB_TAG=v7_default_ens148

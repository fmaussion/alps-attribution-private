# ============================================================================
#  SHARED SETTINGS OF THE ROUND 8 RUNS. Sourced by every round 8 script.
#  Round 7's set-up (gdirs: AdaPBS round 2 L4 tree, OGGM, container), with our own
#  LMR ensemble (data/build_lmr_ens.py):
#    LMR   lmr_ens_v20261105/lmr_mc<LMR_SCALE>/   200 members, years 1-1849
#    HIST  lmr_ens_v20261105/hist/                one series from 1850
#    NAT   lmr_ens_v20261105/nat/                 Mira's 197 members from 1850
# ============================================================================
export ADAPBS_TREE=${ADAPBS_TREE:-pf3.5_mf5_lam12_adapbs_a5v10}
source /home/www/fmaussion/runs/lmr_2025/round7/common.sh

R8_DIR=/home/www/fmaussion/runs/lmr_2025/round8
LMRENS=lmr_ens_v20261105
LMR_SCALE=${LMR_SCALE:-1.0}
LMR_URL=$DATA_URL/$LMRENS/lmr_mc$LMR_SCALE
LMR_DIR=$DATA_DIR/$LMRENS/lmr_mc$LMR_SCALE
HIST8_URL=$DATA_URL/$LMRENS/hist
NAT_URL=$DATA_URL/$LMRENS/nat          # NAT T and P from 1850 (overrides round 7's)
NAT_T_URL=$DATA_URL/$LMRENS/nat
NAT_MEMBERS_FILE=$DATA_DIR/$LAPREC/members_nat.txt
N_LMR=200

# states + permutation runs
STATES_DIR=$R8_DIR/states
STATES_URL_BASE=https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/round8/states

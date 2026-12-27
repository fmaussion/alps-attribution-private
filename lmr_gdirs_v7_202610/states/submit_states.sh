#!/bin/bash
# Build an L4 "1850 state" delta level on a v7 experiment's L3 (see
# build_states.py and README.md).
#
#   ./submit_states.sh <v7 exp> <round5 calibration run> <name> [--test]
#   e.g. ./submit_states.sh sw_pf3.5_mf5_lam12 sw_pf3.5_mf5_lam12_ys1500 sw_pf3.5_mf5_lam12_1850
#
#   --test     chunk 8 (incl. HEF), 4 glaciers, into test_run/<name>/, then
#              check_states.py against the round5 ensemble
#   MEMBERS    default "123 023 117 054 178 010 041" (CLAUDE.md, 2026-10-26)
#   TASKS=ids  resubmit these chunks only
#
# Output tree: states/<name>/RGI62/b_<border>/L4/ (read with
# init_glacier_directories(from_prepro_level=4, prepro_base_url=<its url>))
# and states/<name>/check/ (the runs to 1850, per member and chunk).
set -e

HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../common.sh"

if [ -z "$3" ]; then
    echo "Usage: $0 <v7 exp> <round5 calibration run> <name> [--test]" >&2
    exit 1
fi
EXP=$1; CALRUN=$2; NAME=$3; TEST=$4
export ST_EXP_DIR=$V7_EXPS_DIR/$EXP
BDIR=$(source "$ST_EXP_DIR/config.sh"; printf "b_%03d" "$BORDER")
[ -d "$ST_EXP_DIR/RGI62/$BDIR/L3" ] || { echo "ERROR: no gdirs $ST_EXP_DIR/RGI62/$BDIR/L3" >&2; exit 1; }
R5=/home/www/fmaussion/runs/lmr_2025/round5
export ST_MELT_F_CSV=$R5/output/$CALRUN/dyn_calib_reg11.csv
[ -f "$ST_MELT_F_CSV" ] || { echo "ERROR: no $ST_MELT_F_CSV" >&2; exit 1; }

export ST_GDIR_URL="$V7_EXPS_URL/$EXP/"
export ST_MEMBERS=${MEMBERS:-"123 023 117 054 178 010 041"}
export ST_YS=1000 ST_YE=1850 ST_CHUNK_SIZE=100
# The HIST forcing of the round5 ensemble (submit_ens.sh)
export ST_HIST_T_URL=$DATA_URL/lmr_seas_fullsplit_oldBE_BE_on_all
export ST_NAT_T_URL=$DATA_URL/lmr_seas_fullsplit_oldBE_newnat
export ST_P_URL=$DATA_URL/lmr_seas_fullsplit_oldBE
export ST_P_SHARED=148 ST_P_FROM=1850
export ST_ENS_DIR=$R5/output_ens/ens_pf3.5_mf5_lam12
N_CHUNKS=40
TIME=03:00:00

if [ "$TEST" = "--test" ]; then
    TREE=$HERE/test_run/$NAME; LOGDIR=$HERE/_logs_test/$NAME
    export ST_TEST_IDS="RGI60-11.00897 RGI60-11.00890 RGI60-11.00846 RGI60-11.00807"
    ARRAY=8; CHECK=check
    export ST_STATES_URL="${V7_EXPS_URL%/exps}/states/test_run/$NAME/"
else
    TREE=$HERE/$NAME; LOGDIR=$HERE/_logs/$NAME
    ARRAY=${TASKS:-0-$((N_CHUNKS - 1))}; CHECK=
fi
mkdir -p "$TREE" "$LOGDIR"

echo "------------------------------------------------------------------"
echo "  tree          $TREE (L4, parent $ST_GDIR_URL L3)"
echo "  melt_f        $ST_MELT_F_CSV"
echo "  members       $ST_MEMBERS"
echo "  state         start of $ST_YE, run from $ST_YS"
echo "  HIST forcing  T BE_on_all, P own < $ST_P_FROM then ens$ST_P_SHARED"
echo "  tasks         $ARRAY${ST_TEST_IDS:+ (test: $ST_TEST_IDS)}"
echo "  oggm          $OGGM_REPO@$OGGM_COMMIT"
echo "------------------------------------------------------------------"

jid=$(sbatch --parsable --job-name="st_${NAME}" --array=$ARRAY \
             --cpus-per-task=8 --time=$TIME \
             --mail-user=$MAIL --export=ALL \
             --output="$LOGDIR/run_%A_%a.out" \
             "$HERE/run_states_slurm.sh" "$TREE" $CHECK)
echo "$NAME: $jid"

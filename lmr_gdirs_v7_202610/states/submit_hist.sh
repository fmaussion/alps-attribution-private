#!/bin/bash
# Build an L5 "HIST trajectory" delta level on an L4 state tree (see
# build_hist.py and README.md): each member's HIST run from its 1850 state,
# with the yearly model geometry kept for committed-loss runs.
#
#   ./submit_hist.sh <v7 exp> <L4 tree name> [--test]
#   e.g. ./submit_hist.sh sw_pf3.5_mf5_lam12 sw_pf3.5_mf5_lam12_1850
#
#   --test     the 4 test glaciers of chunk 8, reading the test L4 tree, into
#              test_run/<tree>/ (next to the test L4), then check_hist.py
#   MEMBERS    default: the members of the L4 tree (same default as
#              submit_states.sh)
#   TASKS=ids  resubmit these chunks only
#
# Output: states/<tree>/RGI62/b_<border>/L5/ (read with
# init_glacier_directories(from_prepro_level=5, ...)) and states/<tree>/runs/.
set -e

HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../common.sh"

if [ -z "$2" ]; then
    echo "Usage: $0 <v7 exp> <L4 tree name> [--test]" >&2
    exit 1
fi
EXP=$1; NAME=$2; TEST=$3
export ST_EXP_DIR=$V7_EXPS_DIR/$EXP
BDIR=$(source "$ST_EXP_DIR/config.sh"; printf "b_%03d" "$BORDER")
STATES_URL_BASE="${V7_EXPS_URL%/exps}/states"
export ST_MEMBERS=${MEMBERS:-"123 023 117 054 178 010 041"}
export ST_YS=1850 ST_CHUNK_SIZE=100
export ST_ENS_DIR=/home/www/fmaussion/runs/lmr_2025/round5/output_ens/ens_pf3.5_mf5_lam12
N_CHUNKS=40
TIME=04:00:00

if [ "$TEST" = "--test" ]; then
    TREE=$HERE/test_run/$NAME; LOGDIR=$HERE/_logs_test/${NAME}_hist
    export ST_PARENT_URL="$STATES_URL_BASE/test_run/$NAME/"
    export ST_TEST_IDS="RGI60-11.00897 RGI60-11.00890 RGI60-11.00846 RGI60-11.00807"
    ARRAY=8; CHECK=check
else
    TREE=$HERE/$NAME; LOGDIR=$HERE/_logs/${NAME}_hist
    export ST_PARENT_URL="$STATES_URL_BASE/$NAME/"
    ARRAY=${TASKS:-0-$((N_CHUNKS - 1))}; CHECK=
fi
export ST_STATES_URL=$ST_PARENT_URL
[ -d "$TREE/RGI62/$BDIR/L4" ] || { echo "ERROR: no L4 in $TREE/RGI62/$BDIR" >&2; exit 1; }
mkdir -p "$LOGDIR"

echo "------------------------------------------------------------------"
echo "  tree          $TREE (L5, parent L4 $ST_PARENT_URL)"
echo "  members       $ST_MEMBERS"
echo "  HIST runs     from the $ST_YS states, yearly geometry kept"
echo "  tasks         $ARRAY${ST_TEST_IDS:+ (test: $ST_TEST_IDS)}"
echo "  oggm          $OGGM_REPO@$OGGM_COMMIT"
echo "------------------------------------------------------------------"

jid=$(sbatch --parsable --job-name="sth_${NAME}" --array=$ARRAY \
             --cpus-per-task=8 --time=$TIME \
             --mail-user=$MAIL --export=ALL \
             --output="$LOGDIR/run_%A_%a.out" \
             "$HERE/run_states_slurm.sh" "$TREE" "$CHECK" hist)
echo "$NAME (hist): $jid"

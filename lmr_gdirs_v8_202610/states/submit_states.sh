#!/bin/bash
# Build a round 7 state tree: an L5 delta level on an AdaPBS L4 tree, with each state
# member's HIST climate, its 1850 glaciers and its HIST run from them (build_states.py).
#
#   ./submit_states.sh <name> [--test]
#   e.g. ./submit_states.sh a5v10_1850
#
#   ADAPBS_TREE   the L4 tree (default common.sh: pf3.5_mf5_lam12_adapbs_a5v10)
#   ENS_NAME      the round 7 dataset of that tree (default ens_v8_adapbs_a5v10): the
#                 smoke test compares with it
#   MEMBERS       default "023 007 083 169 118" (the 1850 NAT volume quantiles of
#                 ens_v8_adapbs_a5v10, user 2026-11-02: 5 states)
#   --test        chunk 8, 4 glaciers incl. HEF, into test_run/<name>/, then check_states.py
#   AFTER=jid     start after job jid ended OK
set -e

HERE=$(cd "$(dirname "$0")" && pwd)
export ADAPBS_TREE=${ADAPBS_TREE:-pf3.5_mf5_lam12_adapbs_a5v10}   # AdaPBS round 2 (before common.sh)
source /home/www/fmaussion/runs/lmr_2025/round7/common.sh
[ -n "$1" ] || { echo "Usage: $0 <name> [--test]" >&2; exit 1; }
NAME=$1; TEST=$2
export ST_PARENT_URL=$TREE_URL
export ST_MEMBERS=${MEMBERS:-"023 007 083 169 118"}
export ST_YS=1500 ST_YE=1850 ST_CHUNK_SIZE=100 ST_HIST_URL=$HIST_URL
export ENS_NAME=${ENS_NAME:-ens_v8_adapbs_a5v10}

if [ "$TEST" = "--test" ]; then
    TREE=$HERE/test_run/$NAME; LOGDIR=$HERE/_logs_test/$NAME; ARRAY=8; CHECK=check; TIME=01:00:00
    export ST_TEST_IDS="RGI60-11.00897 RGI60-11.00890 RGI60-11.00846 RGI60-11.00807"
else
    TREE=$HERE/$NAME; LOGDIR=$HERE/_logs/$NAME; ARRAY=${TASKS:-0-39}; CHECK=; TIME=04:00:00
fi
mkdir -p "$TREE" "$LOGDIR"
echo "------------------------------------------------------------------"
echo "  tree      $TREE (L5 on $ST_PARENT_URL)"
echo "  members   $ST_MEMBERS (state at $ST_YE from $ST_YS, then HIST)"
echo "  tasks     $ARRAY${ST_TEST_IDS:+ (test: $ST_TEST_IDS)}${AFTER:+, after $AFTER}"
echo "------------------------------------------------------------------"
jid=$(sbatch --parsable --job-name="st7_${NAME}" --array=$ARRAY \
             ${AFTER:+--dependency=afterok:$AFTER --kill-on-invalid-dep=yes} \
             --cpus-per-task=8 --time=$TIME --mail-user=$MAIL --export=ALL \
             --output="$LOGDIR/run_%A_%a.out" "$HERE/run_states_slurm.sh" "$TREE" $CHECK)
echo "$NAME: $jid"

#!/bin/bash
# Build a round 8 state tree (build_states.py): an L5 on the AdaPBS round 2 L4 with, per state
# member, its climate (LMR member + HIST), its 1850 glaciers (from 1500) and the HIST run from
# them.
#
#   LMR_SCALE=1.0 MEMBERS="..." ./submit_states.sh <name> [--test]
#
#   MEMBERS   the LMR members (pick_states.py: the 1850 volume quantiles of the ensemble)
#   --test    chunk 8, 4 glaciers, into test_run/<name>/, then check_states.py against
#             the round 8 ensemble (ENS_DIR, default output_ens/lmr_mc<scale> or test_run/)
#   AFTER=jid
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../common.sh"
export LMR_SCALE
[ -n "$1" ] || { echo "Usage: $0 <name> [--test]" >&2; exit 1; }
[ -n "$MEMBERS" ] || { echo "MEMBERS is not set" >&2; exit 1; }
NAME=$1; TEST=$2
export ST_PARENT_URL=$TREE_URL ST_MEMBERS="$MEMBERS"
export ST_YS=1500 ST_YE=1850 ST_CHUNK_SIZE=100 ST_LMR_URL=$LMR_URL ST_HIST8_URL=$HIST8_URL
if [ "$TEST" = "--test" ]; then
    TREE=$HERE/test_run/$NAME; LOGDIR=$HERE/_logs_test/$NAME; ARRAY=8; CHECK=check; TIME=01:00:00
    export ST_TEST_IDS="RGI60-11.00897 RGI60-11.00890 RGI60-11.00846 RGI60-11.00807"
    export ENS_DIR=${ENS_DIR:-$R8_DIR/test_run/lmr_mc$LMR_SCALE}
else
    TREE=$HERE/$NAME; LOGDIR=$HERE/_logs/$NAME; ARRAY=${TASKS:-0-39}; CHECK=; TIME=04:00:00
fi
mkdir -p "$TREE" "$LOGDIR"
echo "  tree $TREE (L5 on $ST_PARENT_URL), members $ST_MEMBERS, LMR $ST_LMR_URL"
jid=$(sbatch --parsable --job-name="st8_${NAME}" --array=$ARRAY \
             ${AFTER:+--dependency=afterok:$AFTER --kill-on-invalid-dep=yes} \
             --cpus-per-task=8 --time=$TIME --mail-user=$MAIL --export=ALL \
             --output="$LOGDIR/run_%A_%a.out" "$HERE/run_states_slurm.sh" "$TREE" $CHECK)
echo "$NAME: $jid"

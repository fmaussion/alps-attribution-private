#!/bin/bash
# Round 8 permutation runs: every 1850 state of a round 8 state tree x every NAT climate
# (lmr_ens_v20261105/nat, from 1850), with round 7's run_perm.py.
#
#   STATES="..." ./submit_perm.sh <state tree> <dataset name> [--test]
#
# Post-processing on the login node (run_all.sh does it): round7/merge_ens.py,
# round7/perm/collect_hist.py, preprocess_perm.py, attribution/attr_fraction.py.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../common.sh"
[ -n "$2" ] || { echo "Usage: $0 <state tree> <dataset name> [--test]" >&2; exit 1; }
[ -n "$STATES" ] || { echo "STATES is not set" >&2; exit 1; }
TREE=$1; NAME=$2; TEST=$3
export R6_YS=$PERM_YS R6_STATES="$STATES"
export R6_NAT_T_URL=$NAT_T_URL R6_P_URL=$NAT_URL R6_BATCH_SIZE=$PERM_BATCH_SIZE
if [ "$TEST" = "--test" ]; then
    export R6_STATES_URL="$STATES_URL_BASE/test_run/$TREE/"
    export R6_TEST_IDS="RGI60-11.00897 RGI60-11.00890 RGI60-11.00846 RGI60-11.00807"
    OUT=$HERE/test_run/$NAME; LOGDIR=$HERE/_logs_test/$NAME; TIME=01:00:00
else
    export R6_STATES_URL="$STATES_URL_BASE/$TREE/"
    OUT=$HERE/output/$NAME; LOGDIR=$HERE/_logs/$NAME; TIME=$PERM_TIME
fi
mkdir -p "$OUT" "$LOGDIR"
MEMBERS_FILE=$OUT/members.txt
if [ "$TEST" = "--test" ]; then printf "023\n118\n" > "$MEMBERS_FILE"; else cp $NAT_MEMBERS_FILE "$MEMBERS_FILE"; fi
export R6_MEMBERS=$MEMBERS_FILE
N_MEMBERS=$(grep -c . "$MEMBERS_FILE")
N_BATCHES=$(( (N_MEMBERS + PERM_BATCH_SIZE - 1) / PERM_BATCH_SIZE ))
if [ "$TEST" = "--test" ]; then ARRAY=${TASKS:-8}; else ARRAY=${TASKS:-0-$(( N_BATCHES * PERM_N_CHUNKS - 1 ))}; fi
echo "  perm $OUT: states $R6_STATES from $R6_STATES_URL x $N_MEMBERS NAT ($R6_NAT_T_URL), tasks $ARRAY"
jid=$(sbatch --parsable --job-name="r8p_${NAME}" --array=$ARRAY \
             ${AFTER:+--dependency=afterok:$AFTER --kill-on-invalid-dep=yes} \
             --cpus-per-task=$PERM_CPUS --time=$TIME --mail-user=$MAIL --export=ALL \
             --output="$LOGDIR/run_%A_%a.out" "$HERE/run_perm_slurm.sh" "$OUT/chunks")
echo "$NAME: run=$jid"

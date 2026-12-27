#!/bin/bash
# Submit a round 8 ensemble run: every LMR member (years < 1850) + the single HIST, from
# ENS_YS (1500) on the AdaPBS round 2 L4 tree.
#
#   LMR_SCALE=1.0 ./submit_ens.sh [--test]
#
#   LMR_SCALE  offset scale of the LMR ensemble (lmr_mc<scale>: 0.0, 1.0, 1.5)
#   --test     chunk 8, 4 glaciers incl. HEF, members 001 + 002, into test_run/
#   TASKS=ids  resubmit these array tasks only;  AFTER=jid  start after jid ended OK
#
# Output: output_ens/lmr_mc<scale>/lmr_mira_hist_ens###_reg11.nc (after the merge, printed).
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/common.sh"
export LMR_SCALE
NAME=lmr_mc$LMR_SCALE; TEST=$1
export ENS_YS=${ENS_YS:-1500}
export ENS_BATCH_SIZE=20 ENS_N_CHUNKS=$RUN_N_CHUNKS
ENS_TIME=12:00:00
if [ "$TEST" = "--test" ]; then
    OUT=$HERE/test_run/$NAME; LOGDIR=$HERE/_logs_test/ens_$NAME; ENS_TIME=02:00:00
    export R8E_TEST_IDS="RGI60-11.00897 RGI60-11.00890 RGI60-11.00846 RGI60-11.00807"
else
    OUT=$HERE/output_ens/$NAME; LOGDIR=$HERE/_logs/ens_$NAME
fi
mkdir -p "$OUT" "$LOGDIR"
MEMBERS_FILE=$OUT/members.txt
if [ "$TEST" = "--test" ]; then printf "001\n002\n" > "$MEMBERS_FILE"
else seq -f "%03g" 1 $N_LMR > "$MEMBERS_FILE"; fi
export ENS_MEMBERS=$MEMBERS_FILE
N_MEMBERS=$(grep -c . "$MEMBERS_FILE")
N_BATCHES=$(( (N_MEMBERS + ENS_BATCH_SIZE - 1) / ENS_BATCH_SIZE ))
if [ "$TEST" = "--test" ]; then ARRAY=${TASKS:-8}; N_EXPECT=1
else ARRAY=${TASKS:-0-$(( N_BATCHES * ENS_N_CHUNKS - 1 ))}; N_EXPECT=$ENS_N_CHUNKS; fi
echo "------------------------------------------------------------------"
echo "  dataset    $OUT"
echo "  gdirs      $TREE_URL (L4)"
echo "  LMR        $LMR_URL ($N_MEMBERS members), then HIST $HIST8_URL"
echo "  runs from  $ENS_YS; tasks $ARRAY, $RUN_CPUS cpus, $ENS_TIME${AFTER:+, after $AFTER}"
echo "  oggm       $OGGM_REPO@$OGGM_COMMIT"
echo "------------------------------------------------------------------"
jid=$(sbatch --parsable --job-name="r8e_${NAME}" --array=$ARRAY \
             ${AFTER:+--dependency=afterok:$AFTER} \
             --cpus-per-task=$RUN_CPUS --time=$ENS_TIME \
             --mail-user=$MAIL --export=ALL \
             --output="$LOGDIR/run_%A_%a.out" \
             "$HERE/run_ens_slurm.sh" "$OUT/chunks")
echo "$NAME: run=$jid"
echo "merge on the login node when done:"
echo "  MERGE_JOBS=8 MAIN_MEMBER=001 $LOCAL_PY $R7_DIR/merge_ens.py $OUT $N_EXPECT"

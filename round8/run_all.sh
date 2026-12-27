#!/bin/bash
# The whole round 8 chain for one LMR offset scale, driven from the login node (merges and
# post-processing here: python imports over NFS are slow on the compute nodes).
#
#   LMR_SCALE=1.0 nohup ./run_all.sh > _logs/run_all_mc1.0.log 2>&1 &
#
# 1. ensemble: 200 LMR members + HIST from 1500 (submit_ens.sh) -> merge -> preprocess_ens.py
# 2. the 5 states (pick_states.py) -> state tree states/mc<scale>_1850 (submit_states.sh)
# 3. permutation runs 5 states x 197 NAT (submit_perm.sh) -> merge, collect_hist,
#    preprocess_perm.py -> attribution/attr_fraction.py
# START=2 / START=3 skip the steps already done.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/common.sh"
export LMR_SCALE
NAME=lmr_mc$LMR_SCALE; TREE=mc${LMR_SCALE}_1850; PERM=perm_mc$LMR_SCALE
START=${START:-1}
P=$LOCAL_PY

wait_ok() {   # wait for a job, fail if any task is not COMPLETED
    while squeue -j $1 -h 2>/dev/null | grep -q .; do sleep 120; done
    sleep 30
    local bad=$(sacct -j $1 -n -X --format=State | grep -v -c COMPLETED || true)
    [ "$bad" = "0" ] || { echo "$(date) job $1: $bad tasks not COMPLETED"; exit 1; }
    echo "$(date) job $1 done"
}

if [ $START -le 1 ]; then
    jid=$("$HERE/submit_ens.sh" | sed -n 's/.*run=\([0-9]*\).*/\1/p')
    echo "$(date) ensemble $NAME: $jid"; wait_ok $jid
    MERGE_JOBS=8 MAIN_MEMBER=001 $P -u $R7_DIR/merge_ens.py $HERE/output_ens/$NAME 40
    N_JOBS=8 $P -u $HERE/preprocess_ens.py $NAME
fi
STATES=$($P $HERE/pick_states.py $NAME)
echo "$(date) states of $NAME: $STATES"
if [ $START -le 2 ]; then
    jid=$(MEMBERS="$STATES" "$HERE/states/submit_states.sh" $TREE | sed -n 's/.*: \([0-9]*\)$/\1/p')
    echo "$(date) states $TREE: $jid"; wait_ok $jid
fi
if [ $START -le 3 ]; then
    jid=$(STATES="$STATES" "$HERE/perm/submit_perm.sh" $TREE $PERM | sed -n 's/.*run=\([0-9]*\).*/\1/p')
    echo "$(date) perm $PERM: $jid"; wait_ok $jid
    OUT=$HERE/perm/output/$PERM
    MERGE_JOBS=8 MAIN_MEMBER=none $P -u $R7_DIR/merge_ens.py $OUT 40
    $P -u $R7_DIR/perm/collect_hist.py $OUT $STATES_DIR/$TREE
    N_JOBS=8 $P -u $HERE/perm/preprocess_perm.py $PERM $NAME
fi
cd $HERE/attribution && NAME=$NAME PERM=$PERM $P attr_fraction.py
echo "$(date) ALL DONE $NAME"

#!/bin/bash
# Post-processing of a permutation dataset on the login node (the slurm post job waits on
# priority and hangs on NFS imports): wait for the run array, then merge + collect_hist +
# preprocess_perm + attr_fraction.   ./post_login.sh <run job id> <name>
set -e
JID=$1; NAME=$2
R7=/home/www/fmaussion/runs/lmr_2025/round7; P=/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python
while squeue -j $JID -h 2>/dev/null | grep -q .; do sleep 120; done
BAD=$(sacct -j $JID -n -X --format=State | grep -v -c COMPLETED || true)
[ "$BAD" = "0" ] || { echo "$BAD tasks not COMPLETED"; sacct -j $JID -n -X --format=JobID,State | grep -v COMPLETED; exit 1; }
OUT=$R7/perm/output/$NAME
MERGE_JOBS=8 MAIN_MEMBER=none $P -u $R7/merge_ens.py $OUT 40
$P -u $R7/perm/collect_hist.py $OUT /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v8_202610/states/a5v10_1850
N_JOBS=8 $P -u $R7/perm/preprocess_perm.py $NAME
cd $R7/attribution && PERM=$NAME $P attr_fraction.py

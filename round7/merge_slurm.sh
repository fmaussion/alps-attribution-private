#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --mail-type=FAIL
#
# Merge the chunks of a round 7 ensemble, then the regional CSVs:
#   sbatch --dependency=afterok:<run job> merge_slurm.sh <dataset name>
# (merge_ens.py skips members with missing chunks; rerun it to finish them)
set -e
NAME=$1
source /home/www/fmaussion/runs/lmr_2025/round7/common.sh
OUT=$R7_DIR/output_ens/$NAME
echo "merge $OUT ($(date))"
MERGE_JOBS=8 MAIN_MEMBER=010 $LOCAL_PY -u $R7_DIR/merge_ens.py $OUT $RUN_N_CHUNKS
echo "preprocess $NAME ($(date))"
N_JOBS=8 $LOCAL_PY -u $R7_DIR/preprocess_ens.py $NAME
echo "DONE ($(date))"

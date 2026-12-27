#!/bin/bash
# Slurm part of build_lmr_ens.py (run `stats` and `temp` on the login node first):
#   precip   4 array tasks x 50 LMR members (reads the scale-0 T files)
#   natcut   NAT T + P from 1850 (Mira's 197 members)
#   hist     the single HIST T + P from 1850
#   check    check_lmr_ens.py, after all of the above
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
PY=/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python
LOG=$HERE/_logs
mkdir -p "$LOG"
cd "$HERE"

jp=$(sbatch --parsable -J lmrens_p -p main -c 2 --mem=12G -t 02:00:00 --array=0-3 \
     -o "$LOG/lmrens_precip_%A_%a.out" \
     --wrap "$PY -W ignore build_lmr_ens.py precip \$(seq \$((SLURM_ARRAY_TASK_ID*50+1)) \$((SLURM_ARRAY_TASK_ID*50+50)))")
jn=$(sbatch --parsable -J lmrens_nat -p main -c 2 --mem=12G -t 02:00:00 \
     -o "$LOG/lmrens_natcut_%j.out" \
     --wrap "$PY -W ignore build_lmr_ens.py natcut \$(cat $HERE/unstacked/lmr_BE_on_all_laprec_v20261031/members_nat.txt)")
jh=$(sbatch --parsable -J lmrens_hist -p main -c 2 --mem=12G -t 01:00:00 \
     -o "$LOG/lmrens_hist_%j.out" \
     --wrap "$PY -W ignore build_lmr_ens.py hist")
jc=$(sbatch --parsable -J lmrens_chk -p main -c 2 --mem=24G -t 03:00:00 \
     --dependency=afterok:$jp:$jn:$jh -o "$LOG/lmrens_check_%j.out" \
     --wrap "$PY -W ignore build_lmr_ens.py check")
echo "precip $jp, natcut $jn, hist $jh, check $jc"
echo "results: $HERE/unstacked/lmr_ens_v20261105/checks/summary.txt"

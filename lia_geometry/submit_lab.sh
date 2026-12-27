#!/bin/bash
# Round A of the lever tests: each config x the 18 test glaciers (test_ids.txt: the 17
# Leclercq length records + Aletsch), AdaPBS-recalibrated (lab_calib.py), 2 jobs per
# config (9 glaciers each, alternating so both halves get big and small glaciers).
#   ./submit_lab.sh [config ...]      (default: all of CONFIGS)
cd "$(dirname "$0")"
declare -A CONFIGS=(
  [ref]=""
  [vds2]="lam_ds=2" [vds4]="lam_ds=4" [vds6]="lam_ds=6"
  [glena05]="glen_a_fac=0.5" [glena2]="glen_a_fac=2"
  [tg50]="temp_grad=-0.0050" [tg80]="temp_grad=-0.0080"
  [pg05]="pgrad=0.05" [pg10]="pgrad=0.10"
  [snow]="snow=1"
  [lg2]="lam_gl=2" [lg4]="lam_gl=4" [lg6]="lam_gl=6"
 [ref_m118]="member=118" [vds4_m118]="member=118 lam_ds=4" [lg4_m118]="member=118 lam_gl=4"
  [ad02v4_m118]="member=118 adapt=0.2 lam_ds=4" [ad02v2_m118]="member=118 adapt=0.2 lam_ds=2"
  [ad02l6_m118]="member=118 adapt=0.2 lam_gl=6" [ad02l4_m118]="member=118 adapt=0.2 lam_gl=4"
  [wide]="--mf_range 4 --pf_range 4 --tb_range 4"
  [wide_n200]="--mf_range 4 --pf_range 4 --tb_range 4 --n 200 --it 8"
  [ad02]="adapt=0.2" [ad02v4]="adapt=0.2 lam_ds=4" [ad02v2]="adapt=0.2 lam_ds=2" [ad02l6]="adapt=0.2 lam_gl=6"
)
NAMES=${*:-${!CONFIGS[@]}}
mapfile -t IDS < test_ids.txt
A=""; B=""
for i in "${!IDS[@]}"; do if (( i % 2 )); then B="$B ${IDS[$i]}"; else A="$A ${IDS[$i]}"; fi; done
for c in $NAMES; do
  T=04:00:00; [[ $c == snow* || $c == wide_n200 ]] && T=08:00:00
  for half in A B; do
    ids=${!half}
    j=$(sbatch --parsable --time=$T --job-name=lab_$c --output=_logs/lab_${c}_${half}_%j.out \
        run_lab_slurm.sh "$ids" $c ${CONFIGS[$c]})
    echo "$c $half: job $j"
  done
done

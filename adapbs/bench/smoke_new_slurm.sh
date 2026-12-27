#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
# Smoke test of OGGM fmaussion/oggm@50c97b88 on Aletsch: reference numbers on
# the pf3.5 gdirs (must match 5e9f1332: -1658 / 84.9 / 13.40 and -1224 / 56.8 / 4.00),
# the pf2.5 gdirs load and run, and the time of one run.
set -e
JOB=/work/$SLURM_JOB_USER/$SLURM_JOB_ID
mkdir -p $JOB
singularity exec /home/users/fmaussion/images/oggm_v163.sif bash -s <<EOS
  set -e
  export HOME=$JOB/home; mkdir -p \$HOME/.salem_cache \$HOME/.oggm
  ln -s /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/_sample_data/salem-sample-data-* \$HOME/.salem_cache/
  ln -s /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/_sample_data/oggm-sample-data-* \$HOME/.oggm/
  python3 -m venv --system-site-packages $JOB/venv; source $JOB/venv/bin/activate
  pip install -q --upgrade pip; pip install -q pyarrow; pip install -q --force-reinstall --no-deps netCDF4
  pip install -q --no-deps git+https://github.com/fmaussion/oggm.git@50c97b88669598c0822abd562041e32dd375dc66
  cd /home/www/fmaussion/runs/lmr_2025/adapbs
  for e in sw_pf3.5_mf5_lam12 sw_pf2.5_mf5_lam12; do
    echo "== \$e"
    t0=\$(date +%s.%N)
    ADA_EXP=\$e WORKDIR=$JOB/wd_\$e python aletsch_forward.py 2>&1 | grep -v Warning | tail -4
    echo "two runs + setup: \$(echo "\$(date +%s.%N) - \$t0" | bc) s"
  done
EOS

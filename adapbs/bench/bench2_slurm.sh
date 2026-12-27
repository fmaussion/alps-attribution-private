#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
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
  pip install -q --no-deps git+https://github.com/fmaussion/oggm.git@c9b2f7ad26de9fa6f642ba7250a32d72ddd3990e
  WORKDIR=$JOB/wd python /home/www/fmaussion/runs/lmr_2025/adapbs/bench/bench2.py 2>&1 | grep -E "^exactness|^RGI60|Error|Traceback"
EOS

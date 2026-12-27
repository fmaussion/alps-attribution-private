#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
#SBATCH --qos=normal
#SBATCH --mail-type=FAIL
#
# Growth runs (run_growth.py) on a compute node, in the container with OGGM
# fmaussion/oggm@adapbs (as lia_geometry/run_lab_slurm.sh).
#
#   sbatch --job-name=growth --output=_logs/growth_%j.out run_slurm.sh <run_growth.py args>
#
# Output: lia_growth/out/runs/<LIA_ID>.pkl
set -e
HERE=/home/www/fmaussion/runs/lmr_2025/lia_growth
OGGM_REPO=https://github.com/fmaussion/oggm.git
OGGM_COMMIT=${OGGM_COMMIT:-6af974ca55e32be9a23ada8287f508905761e16a}   # branch adapbs
CONTAINER=/home/users/fmaussion/images/oggm_v163.sif
SAMPLE_DATA_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/_sample_data

JOB=/work/$SLURM_JOB_USER/$SLURM_JOB_ID
mkdir -p "$JOB"
echo "args: $* (job dir $JOB, OGGM $OGGM_COMMIT)"

singularity exec $CONTAINER bash -s <<EOF
  set -e
  export HOME="$JOB/fake_home"
  mkdir -p "\$HOME/.salem_cache" "\$HOME/.oggm"
  ln -s $SAMPLE_DATA_DIR/salem-sample-data-* "\$HOME/.salem_cache/"
  ln -s $SAMPLE_DATA_DIR/oggm-sample-data-* "\$HOME/.oggm/"
  export OGGM_DOWNLOAD_CACHE=/home/data/download
  export OGGM_DOWNLOAD_CACHE_RO=1
  python3 -m venv --system-site-packages "$JOB/venv"
  source "$JOB/venv/bin/activate"
  pip install --quiet --upgrade pip
  pip install --quiet pyarrow
  pip install --quiet --force-reinstall --no-deps netCDF4
  pip install --quiet --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  python -c "import oggm; print('OGGM', oggm.__version__)"
  cd "$HERE"
  LAB_WD=$JOB/wd python run_growth.py $* --nproc \$SLURM_CPUS_PER_TASK
EOF

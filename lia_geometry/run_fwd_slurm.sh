#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=06:00:00
#SBATCH --qos=normal
#SBATCH --mail-type=FAIL
#
# One array task of sample_forward.py: calibrated configs rerun under other forcings
# (members ens010 / ens118, with and without the pre-1850 cooling cool02).
#   sbatch --array=0-19 --job-name=fwd_<tag> --output=_logs/fwd_<tag>_%A_%a.out \
#       run_fwd_slurm.sh <tag> <id_file> <configs comma-separated>
# Output: lia_geometry/forward/<tag>/fwd_###.nc
set -e
TAG=$1; IDF=$2; CONFIGS=$3
LAB=/home/www/fmaussion/runs/lmr_2025/lia_geometry
OGGM_REPO=https://github.com/fmaussion/oggm.git
OGGM_COMMIT=${OGGM_COMMIT:-6af974ca55e32be9a23ada8287f508905761e16a}
CONTAINER=/home/users/fmaussion/images/oggm_v163.sif
SAMPLE_DATA_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/_sample_data
JOB=/work/$SLURM_JOB_USER/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
RUN=$JOB/run
mkdir -p "$RUN"
cp $LAB/glacier_lab.py $LAB/sample_forward.py "$RUN/"
echo "fwd $TAG task $SLURM_ARRAY_TASK_ID: $CONFIGS"
singularity exec $CONTAINER bash -s <<EOS
  set -e
  export HOME="$JOB/fake_home"
  mkdir -p "\$HOME/.salem_cache" "\$HOME/.oggm"
  ln -s $SAMPLE_DATA_DIR/salem-sample-data-* "\$HOME/.salem_cache/"
  ln -s $SAMPLE_DATA_DIR/oggm-sample-data-* "\$HOME/.oggm/"
  export OGGM_DOWNLOAD_CACHE=/home/data/download OGGM_DOWNLOAD_CACHE_RO=1
  export SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID SLURM_ARRAY_TASK_COUNT=$SLURM_ARRAY_TASK_COUNT
  python3 -m venv --system-site-packages "$JOB/venv"
  source "$JOB/venv/bin/activate"
  pip install --quiet --upgrade pip
  pip install --quiet pyarrow
  pip install --quiet --force-reinstall --no-deps netCDF4
  pip install --quiet --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  cd "$RUN"
  LAB_WD=$JOB/wd python sample_forward.py $IDF $RUN/out $CONFIGS \$SLURM_CPUS_PER_TASK
EOS
mkdir -p $LAB/forward/$TAG
rsync -a "$RUN/out/" $LAB/forward/$TAG/
echo "SLURM DONE"

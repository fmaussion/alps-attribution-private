#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=06:00:00
#SBATCH --qos=normal
#SBATCH --mail-type=FAIL
#
# One chunk (= array task id) of lf_regional.py: Alps-wide forward runs with pre-1850
# temperature perturbations, in the container with OGGM fmaussion/oggm@adapbs.
#   LF_EXPS="..." sbatch --array=0-39 --job-name=lf_<tag> --output=_logs/lf_<tag>_%A_%a.out \
#       run_lf_slurm.sh <tag>
# Output: lia_geometry/regional/<tag>/chunk###.nc
set -e
TAG=$1
LAB=/home/www/fmaussion/runs/lmr_2025/lia_geometry
OGGM_REPO=https://github.com/fmaussion/oggm.git
OGGM_COMMIT=${OGGM_COMMIT:-6af974ca55e32be9a23ada8287f508905761e16a}
CONTAINER=/home/users/fmaussion/images/oggm_v163.sif
SAMPLE_DATA_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/_sample_data
JOB=/work/$SLURM_JOB_USER/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
RUN=$JOB/run
mkdir -p "$RUN"
cp $LAB/glacier_lab.py $LAB/lf_regional.py "$RUN/"
echo "lf $TAG chunk $SLURM_ARRAY_TASK_ID: $LF_EXPS"
singularity exec $CONTAINER bash -s <<EOS
  set -e
  export HOME="$JOB/fake_home"
  mkdir -p "\$HOME/.salem_cache" "\$HOME/.oggm"
  ln -s $SAMPLE_DATA_DIR/salem-sample-data-* "\$HOME/.salem_cache/"
  ln -s $SAMPLE_DATA_DIR/oggm-sample-data-* "\$HOME/.oggm/"
  export OGGM_DOWNLOAD_CACHE=/home/data/download OGGM_DOWNLOAD_CACHE_RO=1
  export LF_EXPS="$LF_EXPS"
  python3 -m venv --system-site-packages "$JOB/venv"
  source "$JOB/venv/bin/activate"
  pip install --quiet --upgrade pip
  pip install --quiet pyarrow
  pip install --quiet --force-reinstall --no-deps netCDF4
  pip install --quiet --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  cd "$RUN"
  LAB_WD=$JOB/wd python lf_regional.py $SLURM_ARRAY_TASK_ID $RUN/out \$SLURM_CPUS_PER_TASK
EOS
mkdir -p $LAB/regional/$TAG
rsync -a "$RUN/out/" $LAB/regional/$TAG/
echo "SLURM DONE"

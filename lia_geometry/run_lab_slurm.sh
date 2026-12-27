#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=04:00:00
#SBATCH --qos=normal
#SBATCH --mail-type=FAIL
#
# Lever-aware AdaPBS calibrations (lab_calib.py) of one or more glaciers, one after
# the other, on a compute node, in the container with OGGM fmaussion/oggm@adapbs.
#
#   sbatch --job-name=lab_<tag> --output=_logs/lab_<tag>_%j.out \
#       run_lab_slurm.sh "<RGI ids>" <tag> [lever=value ...] [lab_calib.py options]
#
# Output: lia_geometry/calib/<RGI>_<tag>.nc
set -e
IDS=$1
# "@<file>" in an array job: this task takes every SLURM_ARRAY_TASK_COUNT-th id of <file>
if [[ $IDS == @* ]]; then
  mapfile -t ALL < "${IDS:1}"
  IDS=""
  for i in "${!ALL[@]}"; do
    (( i % SLURM_ARRAY_TASK_COUNT == SLURM_ARRAY_TASK_ID )) && IDS="$IDS ${ALL[$i]}"
  done
fi
TAG=$2
shift 2
LAB=/home/www/fmaussion/runs/lmr_2025/lia_geometry
OGGM_REPO=https://github.com/fmaussion/oggm.git
OGGM_COMMIT=${OGGM_COMMIT:-6af974ca55e32be9a23ada8287f508905761e16a}   # branch adapbs
CONTAINER=/home/users/fmaussion/images/oggm_v163.sif
SAMPLE_DATA_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/_sample_data

JOB=/work/$SLURM_JOB_USER/$SLURM_JOB_ID
RUN=$JOB/run
mkdir -p "$RUN/calib"
cp $LAB/glacier_lab.py $LAB/lab_calib.py "$RUN/"
echo "$IDS $TAG: $* (job dir $RUN, OGGM $OGGM_COMMIT)"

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
  python -c "import oggm, oggm.core.adapbs; print('OGGM', oggm.__version__)"
  cd "$RUN"
  for RGI in $IDS; do
    echo "=== \$RGI start \$(date +%T)"
    LAB_WD=$JOB/wd_\$RGI python lab_calib.py \$RGI $TAG --workers \$SLURM_CPUS_PER_TASK $* \
      || echo "=== \$RGI FAILED"
  done
EOF

rsync -a "$RUN/calib/" $LAB/calib/
echo "SLURM DONE"

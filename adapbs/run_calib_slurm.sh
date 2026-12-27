#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=04:00:00
#SBATCH --qos=normal
#SBATCH --mail-type=FAIL
#
# One AdaPBS calibration of one glacier on a compute node: the laptop scripts
# (adapbs/laptop/calib_aletsch.py + analyse.py, with aletsch_forward.py in dl/),
# run unchanged in /work, with OGGM from fmaussion/oggm@adapbs in the container.
#
#   sbatch --job-name=ada_<tag> run_calib_slurm.sh <RGI_ID> <tag> [calib_aletsch.py options]
#
# Output: adapbs/out/<RGI_ID>_<tag>{.nc,_raw.pkl,_pairwise.png,_series.png},
#         adapbs/_logs/ (slurm log; the analyse.py summary is in it too)
set -e
RGI=$1
TAG=$2
shift 2
ADA=/home/www/fmaussion/runs/lmr_2025/adapbs
OGGM_REPO=https://github.com/fmaussion/oggm.git
OGGM_COMMIT=50c97b88669598c0822abd562041e32dd375dc66      # branch adapbs (incl. upstream speed-ups #2024, #2025)
CONTAINER=/home/users/fmaussion/images/oggm_v163.sif
SAMPLE_DATA_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/_sample_data

JOB=/work/$SLURM_JOB_USER/$SLURM_JOB_ID
RUN=$JOB/run
mkdir -p "$RUN/dl"
cp $ADA/laptop/calib_aletsch.py $ADA/laptop/analyse.py "$RUN/"
cp $ADA/aletsch_forward.py "$RUN/dl/"
echo "$RGI $TAG: $* (job dir $RUN)"

singularity exec $CONTAINER bash -s <<EOF
  set -e
  export HOME="$JOB/fake_home"
  mkdir -p "\$HOME/.salem_cache" "\$HOME/.oggm"
  ln -s $SAMPLE_DATA_DIR/salem-sample-data-* "\$HOME/.salem_cache/"
  ln -s $SAMPLE_DATA_DIR/oggm-sample-data-* "\$HOME/.oggm/"
  python3 -m venv --system-site-packages "$JOB/venv"
  source "$JOB/venv/bin/activate"
  pip install --quiet --upgrade pip
  pip install --quiet pyarrow
  pip install --quiet --force-reinstall --no-deps netCDF4
  pip install --quiet --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  python -c "import oggm, oggm.core.adapbs; print('OGGM', oggm.__version__)"
  cd "$RUN"
  export RGI_ID=$RGI
  python calib_aletsch.py --workers $SLURM_CPUS_PER_TASK --tag $TAG $*
  python analyse.py $TAG
EOF

mkdir -p $ADA/out
rsync -a "$RUN/out/" $ADA/out/
echo "SLURM DONE"

#!/bin/bash
#
#SBATCH --ntasks=1
#SBATCH --mail-type=FAIL
#SBATCH --qos=normal
#
# One chunk of an AdaPBS L4 build (array task = chunk of 100). Do not run
# this directly - submit_adapbs.sh exports AB_* and sets the resources.
#
#   $1   output tree (adapbs/<name>, or adapbs/test_run/<name>)
#   $2   "check" to run check_adapbs.py after the build (smoke test), or ""

set -e

TREE=$1
CHECK=$2
source /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v8_202610/common.sh
source "$AB_EXP_DIR/config.sh"
# The OGGM of the calibration (fmaussion/oggm@adapbs: master 5e9f1332 +
# speed-ups #2024/#2025 + adapbs; same model output as 5e9f1332)
OGGM_REPO=https://github.com/fmaussion/oggm.git
OGGM_COMMIT=50c97b88669598c0822abd562041e32dd375dc66
CHUNK_IDX=${SLURM_ARRAY_TASK_ID:-0}
echo "AdaPBS L4 $TREE, chunk $CHUNK_IDX"

OGGM_WORKDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/wd"
mkdir -p "$OGGM_WORKDIR"
export OGGM_WORKDIR
export OGGM_DOWNLOAD_CACHE=/home/data/download
export OGGM_DOWNLOAD_CACHE_RO=1
export OGGM_EXTRACT_DIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/oggm_tmp"
for d in "$OGGM_WORKDIR" "$OGGM_WORKDIR/check"; do
    mkdir -p "$d/cache/cluster.klima.uni-bremen.de"
    ln -sfn /home/www/fmaussion "$d/cache/cluster.klima.uni-bremen.de/~fmaussion"
done
export LRU_MAXSIZE=1000
OGGM_OUTDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/out"
export OGGM_OUTDIR
export AB_CHUNK_IDX=$CHUNK_IDX AB_BORDER=$BORDER AB_PARAMS_FILE="$AB_EXP_DIR/params.cfg"

run_in_container () {
singularity exec $CONTAINER bash -s <<EOF
  set -e
  export HOME="$OGGM_WORKDIR/fake_home"
  mkdir -p "\$HOME/.salem_cache" "\$HOME/.oggm"
  ln -sf $SAMPLE_DATA_DIR/salem-sample-data-* "\$HOME/.salem_cache/"
  ln -sf $SAMPLE_DATA_DIR/oggm-sample-data-* "\$HOME/.oggm/"
  if [ ! -d "$OGGM_WORKDIR/oggm_env" ]; then
    python3 -m venv --system-site-packages "$OGGM_WORKDIR/oggm_env"
    source "$OGGM_WORKDIR/oggm_env/bin/activate"
    pip install --quiet --upgrade pip setuptools
    pip install --quiet pyarrow
    pip install --quiet --force-reinstall --no-deps netCDF4
    pip install --quiet --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  fi
  source "$OGGM_WORKDIR/oggm_env/bin/activate"
  ulimit -n 65000
  python -u $1
EOF
}

run_in_container "$V8_DIR/adapbs/build_adapbs.py"

echo "Copying files..."
mkdir -p "$TREE"
rsync -a "$OGGM_OUTDIR/" "$TREE/"

if [ "$CHECK" = "check" ]; then
    run_in_container "$V8_DIR/adapbs/check_adapbs.py"
fi
echo "SLURM DONE"

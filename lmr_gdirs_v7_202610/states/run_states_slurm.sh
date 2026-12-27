#!/bin/bash
#
#SBATCH --ntasks=1
#SBATCH --mail-type=FAIL
#SBATCH --qos=normal
#
# One chunk of a state-tree build (array task = chunk of 100). Do not run
# this directly - submit_states.sh / submit_hist.sh export ST_* and set the
# resources.
#
#   $1   output tree (states/<name>, or states/test_run/<name>)
#   $2   "check" to run the check script after the build (smoke test), or ""
#   $3   which build: states (L4, build_states.py + check_states.py, the
#        default) or hist (L5, build_hist.py + check_hist.py)

set -e

TREE=$1
CHECK=$2
KIND=${3:-states}
source /home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v7_202610/common.sh
source "$ST_EXP_DIR/config.sh"
CHUNK_IDX=${SLURM_ARRAY_TASK_ID:-0}
echo "States $TREE, chunk $CHUNK_IDX"

OGGM_WORKDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/wd"
mkdir -p "$OGGM_WORKDIR"
export OGGM_WORKDIR
export OGGM_DOWNLOAD_CACHE=/home/data/download
export OGGM_DOWNLOAD_CACHE_RO=1
export OGGM_EXTRACT_DIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/oggm_tmp"
mkdir -p "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de"
ln -s /home/www/fmaussion "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de/~fmaussion"
# check_states.py works in wd/check: it needs the same link, or it downloads
mkdir -p "$OGGM_WORKDIR/check/cache/cluster.klima.uni-bremen.de"
ln -s /home/www/fmaussion "$OGGM_WORKDIR/check/cache/cluster.klima.uni-bremen.de/~fmaussion"
export LRU_MAXSIZE=1000
OGGM_OUTDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/out"
export OGGM_OUTDIR
export ST_CHUNK_IDX=$CHUNK_IDX ST_BORDER=$BORDER ST_PARAMS_FILE="$ST_EXP_DIR/params.cfg"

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
    pip install --upgrade pip setuptools
    pip install pyarrow
    pip install --quiet --force-reinstall --no-deps netCDF4
    pip install --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  fi
  source "$OGGM_WORKDIR/oggm_env/bin/activate"
  ulimit -n 65000
  cp $NETRC ~/.netrc
  export PYTHONPATH="$V7_DIR:\$PYTHONPATH"
  python -u $1
EOF
}

run_in_container "$V7_DIR/states/build_$KIND.py"

echo "Copying files..."
mkdir -p "$TREE"
rsync -a "$OGGM_OUTDIR/" "$TREE/"

if [ "$CHECK" = "check" ]; then
    export ST_CHECK_DIR="$TREE/check"
    run_in_container "$V7_DIR/states/check_$KIND.py"
fi
echo "SLURM DONE"

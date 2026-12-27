#!/bin/bash
#
#SBATCH --ntasks=1
#SBATCH --mail-type=FAIL
#SBATCH --qos=normal
#
# One chunk of a round 7 state-tree build (array task = chunk of 100). Do not run this
# directly - submit_states.sh exports ST_* and sets the resources.
#
#   $1   output tree (states/<name>, or states/test_run/<name>)
#   $2   "check" to run check_states.py after the build (smoke test), or ""

set -e

TREE=$1
CHECK=$2
source /home/www/fmaussion/runs/lmr_2025/round7/common.sh
source "$V8_EXPS_DIR/$V8_EXP/config.sh"
CHUNK_IDX=${SLURM_ARRAY_TASK_ID:-0}
echo "State tree $TREE, chunk $CHUNK_IDX"

OGGM_WORKDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/wd"
mkdir -p "$OGGM_WORKDIR"
export OGGM_WORKDIR
export OGGM_DOWNLOAD_CACHE=/home/data/download
export OGGM_DOWNLOAD_CACHE_RO=1
export OGGM_EXTRACT_DIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/oggm_tmp"
mkdir -p "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de"
ln -sfn /home/www/fmaussion "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de/~fmaussion"
export LRU_MAXSIZE=1000
OGGM_OUTDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/out"
export OGGM_OUTDIR
export ST_CHUNK_IDX=$CHUNK_IDX ST_BORDER=$BORDER ST_PARAMS_FILE="$V8_EXPS_DIR/$V8_EXP/params.cfg"

singularity exec $CONTAINER bash -s <<EOF
  set -e
  export HOME="$OGGM_WORKDIR/fake_home"
  mkdir -p "\$HOME/.salem_cache" "\$HOME/.oggm"
  ln -sf $SAMPLE_DATA_DIR/salem-sample-data-* "\$HOME/.salem_cache/"
  ln -sf $SAMPLE_DATA_DIR/oggm-sample-data-* "\$HOME/.oggm/"
  python3 -m venv --system-site-packages "$OGGM_WORKDIR/oggm_env"
  source "$OGGM_WORKDIR/oggm_env/bin/activate"
  pip install --quiet --upgrade pip setuptools
  pip install --quiet pyarrow
  pip install --quiet --force-reinstall --no-deps netCDF4
  pip install --quiet --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  ulimit -n 65000
  export PYTHONPATH="$V8_DIR:\$PYTHONPATH"
  python -u $V8_DIR/states/build_states.py
EOF

echo "Copying files..."
mkdir -p "$TREE"
rsync -a "$OGGM_OUTDIR/" "$TREE/"
if [ "$CHECK" = "check" ]; then
    $LOCAL_PY $V8_DIR/states/check_states.py "$TREE" "$R7_DIR/output_ens/$ENS_NAME"
fi
echo "SLURM DONE"

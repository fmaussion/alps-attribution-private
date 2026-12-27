#!/bin/bash
#
#SBATCH --ntasks=1
#SBATCH --mail-type=FAIL
#SBATCH --qos=normal
#
# One chunk of a round 5 run (array task = chunk index): dynamic melt_f
# calibration, keeping its run. Do not run this directly - it is submitted
# by submit.sh, which sets the resources and the array.
#
#   $1   v7 experiment folder (lmr_gdirs_v7_202610/exps/<exp>)
#   $2   where the chunk files go (output/<run>/chunks)
#   $3   "test": the TEST_IDS glaciers from the test_run/ gdirs
#   $4   Hugonnet target shift in kg m-2 yr-1 (empty: none)

# Abort whenever a single step fails. Without this, bash will just continue on errors.
set -e

EXP_DIR=$1
CHUNK_DIR=$2
EXP=$(basename "$EXP_DIR")
source /home/www/fmaussion/runs/lmr_2025/round5/common.sh
source "$EXP_DIR/config.sh"
CHUNK_IDX=${SLURM_ARRAY_TASK_ID:-0}
GDIR_URL="$V7_EXPS_URL/$EXP/"
RUN_TEST_IDS=""
if [ "$3" = "test" ]; then
    GDIR_URL="$V7_EXPS_URL/$EXP/test_run/"
    RUN_TEST_IDS="$TEST_IDS"
fi
HUG_SHIFT=$4

echo "Experiment: $EXP, chunk $CHUNK_IDX (size $RUN_CHUNK_SIZE), Hugonnet shift '${HUG_SHIFT}' -> $CHUNK_DIR"

# On every node, when slurm starts a job, it will make sure the directory
# /work/username exists and is writable by the jobs user.
OGGM_WORKDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/wd"
mkdir -p "$OGGM_WORKDIR"
export OGGM_WORKDIR
echo "Workdir for this run: $OGGM_WORKDIR"

# Use the local data download cache (it holds ~oggm, i.e. the L1/L2 parents)
export OGGM_DOWNLOAD_CACHE=/home/data/download
export OGGM_DOWNLOAD_CACHE_RO=1
export OGGM_EXTRACT_DIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/oggm_tmp"

# Link www fmaussion data here to avoid useless downloads (the v7 gdirs)
mkdir -p "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de"
ln -s /home/www/fmaussion "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de/~fmaussion"

export LRU_MAXSIZE=1000

OGGM_OUTDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/out"
export OGGM_OUTDIR
echo "Output dir for this run: $OGGM_OUTDIR"

# All commands in the EOF block run inside of the container
singularity exec $CONTAINER bash -s <<EOF
  set -e
  # Fake home, with the salem and OGGM sample data (no GitHub downloads)
  export HOME="$OGGM_WORKDIR/fake_home"
  mkdir "\$HOME"
  mkdir "\$HOME/.salem_cache" "\$HOME/.oggm"
  ln -s $SAMPLE_DATA_DIR/salem-sample-data-* "\$HOME/.salem_cache/"
  ln -s $SAMPLE_DATA_DIR/oggm-sample-data-* "\$HOME/.oggm/"
  python3 -m venv --system-site-packages "$OGGM_WORKDIR/oggm_env"
  source "$OGGM_WORKDIR/oggm_env/bin/activate"
  pip install --upgrade pip setuptools
  pip install pyarrow
  pip install --quiet --force-reinstall --no-deps netCDF4
  # The same OGGM as the gdirs
  pip install --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  if [ -n "$OGGM_PATCH" ]; then
    SITE=\$(python -c "import importlib.util as u, os; print(os.path.dirname(u.find_spec('oggm').submodule_search_locations[0]))")
    (cd "\$SITE" && git apply -p1 "$OGGM_PATCH")
    echo "Applied $OGGM_PATCH to \$SITE"
  fi
  ulimit -n 65000
  cp $NETRC ~/.netrc
  export PYTHONPATH="$V7_DIR:$R5_DIR:\$PYTHONPATH"
  export R5_GDIR_URL="$GDIR_URL"
  export R5_TEST_IDS="$RUN_TEST_IDS"
  export R5_PARAMS_FILE="$EXP_DIR/params.cfg"
  export R5_CHUNK_IDX=$CHUNK_IDX
  export R5_CHUNK_SIZE=$RUN_CHUNK_SIZE
  export R5_DYN_YS=$DYN_YS
  export R5_BORDER=$BORDER
  export R5_CALIB=$CALIB
  export R5_SELECT=$SELECT
  export R5_DYN_ERR_FACTOR=$DYN_ERR_FACTOR
  export R5_DYN_MAXITER=$DYN_MAXITER
  export R5_DYN_STEP_MIN=$DYN_STEP_MIN
  export R5_DYN_ID=$DYN_ID
  export R5_HUG_SHIFT="$HUG_SHIFT"
  export R5_RUN_YS="$RUN_YS"
  export R5_RUN_ID=$RUN_ID
  python $R5_DIR/run_dyn.py
EOF

echo "Copying files..."
mkdir -p "$CHUNK_DIR"
rsync -avh "$OGGM_OUTDIR/" "$CHUNK_DIR/"

echo "SLURM DONE"

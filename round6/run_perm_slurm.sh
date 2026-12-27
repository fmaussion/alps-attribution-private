#!/bin/bash
#
#SBATCH --ntasks=1
#SBATCH --mail-type=FAIL
#SBATCH --qos=normal
#
# One task of the round 6 permutation runs (array task = chunk + batch of
# NAT members). Do not run this directly - submit_perm.sh exports R6_* and
# sets the resources and the array.
#
#   $1   where the chunk files go (<dataset>/chunks)
#   $2   the python script (default run_perm.py; run_commit.py for the
#        committed-loss runs, submit_commit.sh)

set -e

CHUNK_DIR=$1
SCRIPT=${2:-run_perm.py}
source /home/www/fmaussion/runs/lmr_2025/round6/common.sh
source "$R6_EXP_DIR/config.sh"
TASK=${SLURM_ARRAY_TASK_ID:-0}
# task -> (batch, chunk): chunks vary fastest
CHUNK_IDX=$(( TASK % PERM_N_CHUNKS ))
BATCH=$(( TASK / PERM_N_CHUNKS ))
echo "Task $TASK = chunk $CHUNK_IDX x batch $BATCH -> $CHUNK_DIR"

OGGM_WORKDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/wd"
mkdir -p "$OGGM_WORKDIR"
export OGGM_WORKDIR
export OGGM_DOWNLOAD_CACHE=/home/data/download
export OGGM_DOWNLOAD_CACHE_RO=1
export OGGM_EXTRACT_DIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/oggm_tmp"
mkdir -p "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de"
ln -s /home/www/fmaussion "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de/~fmaussion"
export LRU_MAXSIZE=1000
OGGM_OUTDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/out"
export OGGM_OUTDIR

singularity exec $CONTAINER bash -s <<EOF
  set -e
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
  pip install --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  ulimit -n 65000
  cp $NETRC ~/.netrc
  export PYTHONPATH="$V7_DIR:\$PYTHONPATH"
  export R6_PARAMS_FILE="$R6_EXP_DIR/params.cfg"
  export R6_BORDER=$BORDER
  export R6_CHUNK_IDX=$CHUNK_IDX
  export R6_CHUNK_SIZE=$PERM_CHUNK_SIZE
  export R6_BATCH=$BATCH
  python -u $R6_DIR/$SCRIPT
EOF

echo "Copying files..."
mkdir -p "$CHUNK_DIR"
rsync -a "$OGGM_OUTDIR/" "$CHUNK_DIR/"
echo "SLURM DONE"

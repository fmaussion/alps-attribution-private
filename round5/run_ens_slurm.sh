#!/bin/bash
#
#SBATCH --ntasks=1
#SBATCH --mail-type=FAIL
#SBATCH --qos=normal
#
# One task of a round 5 ensemble run (array task = chunk + batch of members).
# Do not run this directly - it is submitted by submit_ens.sh, which exports
# ENS_* and sets the resources and the array.
#
#   $1   v7 experiment folder (lmr_gdirs_v7_202610/exps/<exp>)
#   $2   where the chunk files go (<dataset>/chunks)

set -e

EXP_DIR=$1
CHUNK_DIR=$2
EXP=$(basename "$EXP_DIR")
source /home/www/fmaussion/runs/lmr_2025/round5/common.sh
source "$EXP_DIR/config.sh"
TASK=${SLURM_ARRAY_TASK_ID:-0}
# task -> (batch, chunk): chunks vary fastest
CHUNK_IDX=$(( TASK % ENS_N_CHUNKS ))
BATCH=$(( TASK / ENS_N_CHUNKS ))
GDIR_URL="$V7_EXPS_URL/$EXP/"

echo "Experiment: $EXP, task $TASK = chunk $CHUNK_IDX x batch $BATCH -> $CHUNK_DIR"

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
  export PYTHONPATH="$V7_DIR:$R5_DIR:\$PYTHONPATH"
  export R5E_GDIR_URL="$GDIR_URL"
  export R5E_PARAMS_FILE="$EXP_DIR/params.cfg"
  export R5E_BORDER=$BORDER
  export R5E_CHUNK_IDX=$CHUNK_IDX
  export R5E_CHUNK_SIZE=$RUN_CHUNK_SIZE
  export R5E_YS=$ENS_YS
  export R5E_MELT_F_CSV="$ENS_MELT_F_CSV"
  export R5E_MEMBERS="$ENS_MEMBERS"
  export R5E_BATCH=$BATCH
  export R5E_BATCH_SIZE=$ENS_BATCH_SIZE
  export R5E_HIST_T_URL="$ENS_HIST_T_URL"
  export R5E_NAT_T_URL="$ENS_NAT_T_URL"
  export R5E_P_URL="$ENS_P_URL"
  export R5E_HIST_P_SHARED="$ENS_HIST_P_SHARED"
  export R5E_HIST_P_FROM="$ENS_HIST_P_FROM"
  python $R5_DIR/run_ens.py
EOF

echo "Copying files..."
mkdir -p "$CHUNK_DIR"
rsync -a "$OGGM_OUTDIR/" "$CHUNK_DIR/"
echo "SLURM DONE"

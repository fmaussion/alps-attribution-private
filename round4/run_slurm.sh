#!/bin/bash
#
#SBATCH --ntasks=1
#SBATCH --mail-type=FAIL
#SBATCH --qos=normal
#
# One chunk of a round 4 run (array task = chunk index). Do not run this
# directly - it is submitted by submit.sh or submit_ens.sh, which set the
# resources and the array.
#
#   $1   v5 experiment name (lmr_gdirs_v5_202610/exps/<exp>)
#   $2   where the chunk files go (e.g. round4/sensitivity/output/<exp>/chunks)
#   $3   "dyn": calibrate melt_f per glacier first (see run_hist.py)
#        "ens": an ensemble run (run_ens.py). The array task is then
#        batch * ENS_N_CHUNKS + chunk, and these come from the environment
#        (exported by submit_ens.sh): ENS_MEMBERS, ENS_BATCH_SIZE,
#        ENS_N_CHUNKS, ENS_MELT_F_CSV

# Abort whenever a single step fails. Without this, bash will just continue on errors.
set -e

source /home/www/fmaussion/runs/lmr_2025/round4/common.sh

EXP=$1
CHUNK_DIR=$2
DYN_CALIB=""; [ "$3" = "dyn" ] && DYN_CALIB=1
CHUNK_IDX=${SLURM_ARRAY_TASK_ID:-0}
PY_SCRIPT=run_hist.py
ENS_BATCH=""
if [ "$3" = "ens" ]; then
    PY_SCRIPT=run_ens.py
    ENS_BATCH=$(( CHUNK_IDX / ENS_N_CHUNKS ))
    CHUNK_IDX=$(( CHUNK_IDX % ENS_N_CHUNKS ))
    echo "Ensemble run: batch $ENS_BATCH of $ENS_BATCH_SIZE members from $ENS_MEMBERS"
fi
source "$V5_EXPS_DIR/$EXP/config.sh"
# The centerlines gdirs need the model oggm_prepro used for them
EVOLUTION_MODEL=""
if [ "$GEOM_OPT" = "--centerlines" ]; then EVOLUTION_MODEL=FluxBased; fi

echo "Experiment: $EXP, chunk $CHUNK_IDX (size $RUN_CHUNK_SIZE) -> $CHUNK_DIR"

# On every node, when slurm starts a job, it will make sure the directory
# /work/username exists and is writable by the jobs user.
# We create a sub-directory there for this job to store its runtime data at.
OGGM_WORKDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/wd"
mkdir -p "$OGGM_WORKDIR"
export OGGM_WORKDIR
echo "Workdir for this run: $OGGM_WORKDIR"

# Use the local data download cache
export OGGM_DOWNLOAD_CACHE=/home/data/download
export OGGM_DOWNLOAD_CACHE_RO=1
export OGGM_EXTRACT_DIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/oggm_tmp"

# Link www fmaussion data here to avoid useless downloads (the v5 gdirs)
mkdir -p "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de"
ln -s /home/www/fmaussion "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de/~fmaussion"

# Add other useful defaults
export LRU_MAXSIZE=1000

OGGM_OUTDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/out"
export OGGM_OUTDIR
echo "Output dir for this run: $OGGM_OUTDIR"

# All commands in the EOF block run inside of the container
singularity exec $CONTAINER bash -s <<EOF
  set -e
  # Setup a fake home dir inside of our workdir, so we don't clutter the actual shared homedir with potentially incompatible stuff.
  export HOME="$OGGM_WORKDIR/fake_home"
  mkdir "\$HOME"
  # The salem and OGGM sample data, so that nothing is downloaded from GitHub
  mkdir "\$HOME/.salem_cache" "\$HOME/.oggm"
  ln -s $V5_DIR/_sample_data/salem-sample-data-* "\$HOME/.salem_cache/"
  ln -s $V5_DIR/_sample_data/oggm-sample-data-* "\$HOME/.oggm/"
  # Create a venv that _does_ use system-site-packages, since everything is already installed on the container.
  python3 -m venv --system-site-packages "$OGGM_WORKDIR/oggm_env"
  source "$OGGM_WORKDIR/oggm_env/bin/activate"
  pip install --upgrade pip setuptools
  pip install pyarrow
  pip install --quiet --force-reinstall --no-deps netCDF4
  # The same OGGM as the v5 gdirs, patch included
  pip install --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  if [ -n "$OGGM_PATCH" ]; then
    SITE=\$(python -c "import importlib.util as u, os; print(os.path.dirname(u.find_spec('oggm').submodule_search_locations[0]))")
    (cd "\$SITE" && git apply -p1 "$OGGM_PATCH")
    echo "Applied $OGGM_PATCH to \$SITE"
  fi
  # Increase number of allowed open file descriptors
  ulimit -n 65000
  cp $NETRC ~/.netrc
  # The custom climate task (ensemble runs)
  export PYTHONPATH="$V5_DIR:\$PYTHONPATH"
  # Finally, the run
  export R4_GDIR_URL="$V5_EXPS_URL/$EXP/"
  export R4_PARAMS_FILE="$V5_EXPS_DIR/$EXP/params.cfg"
  export R4_EVOLUTION_MODEL="$EVOLUTION_MODEL"
  export R4_CHUNK_IDX=$CHUNK_IDX
  export R4_CHUNK_SIZE=$RUN_CHUNK_SIZE
  export R4_RUN_ID=$RUN_ID
  export R4_YS=$RUN_YS
  export R4_DYN_CALIB=$DYN_CALIB
  export R4_DYN_YS=$DYN_YS
  export R4_DYN_ERR_FACTOR=$DYN_ERR_FACTOR
  export R4_DYN_MAXITER=$DYN_MAXITER
  export R4_DYN_STEP_MIN=$DYN_STEP_MIN
  export R4_MELT_F_CSV="$ENS_MELT_F_CSV"
  export R4_ENS_MEMBERS="$ENS_MEMBERS"
  export R4_ENS_BATCH="$ENS_BATCH"
  export R4_ENS_BATCH_SIZE="$ENS_BATCH_SIZE"
  export R4_HIST_DIR="$ENS_HIST_DIR"
  export R4_LMR_URL="$LMR_URL"
  export R4_NAT_URL="${ENS_NAT_URL:-$LMR_URL}"
  python $R4_DIR/$PY_SCRIPT
EOF

# Write out
echo "Copying files..."
mkdir -p "$CHUNK_DIR"
rsync -avh "$OGGM_OUTDIR/" "$CHUNK_DIR/"

# Print a final message so you can actually see it being done in the output log.
echo "SLURM DONE"

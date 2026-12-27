#!/bin/bash
#
#SBATCH --ntasks=1
#SBATCH --mail-type=FAIL
#SBATCH --qos=normal
#
# Run one stage (tb or build) of a v8 run. Do not run this directly - it is submitted by
# submit.sh from inside an experiment folder (exps/<exp>), which sets the job
# name, the resources and the array. Everything about WHAT is run comes from
# that folder's config.sh, plus set_mode in common.sh.
#
#   $1   level to start from   (1, 2, 3a)
#   $2   level to stop at      (3a, 3)
#   $3   RGI region
#   $4   chunk size (the submit script decides it, so both agree)
#   $5   "test" for a smoke test: the TEST_IDS glaciers, into test_run/
#   $6   tb (the temp bias run) or build

# Abort whenever a single step fails. Without this, bash will just continue on errors.
set -e

# The experiment folder we were submitted from is on shared storage: this is
# where the stages hand the glacier directories over to each other, and where
# config.sh and params.cfg live.
SUBMIT_DIR=$SLURM_SUBMIT_DIR
source "$SUBMIT_DIR/config.sh"

FROM=$1
TO=$2
# 10# forces base 10: printf "%02d" 08 is an "invalid octal number"
OGGM_RGI_REG=`printf "%02d" "$((10#$3))"`
CHUNK_SIZE=$4
TEST=$5
MODE=$6
CHUNK_IDX=${SLURM_ARRAY_TASK_ID:-0}
export OGGM_RGI_REG

# A test run keeps its glacier directories out of the real output tree, but
# still reads config.sh and params.cfg from the experiment folder.
if [ "$TEST" = "test" ]; then
    OUT_ROOT="$SUBMIT_DIR/test_run"
    TEST_ARGS="--test --test-ids $TEST_IDS"
else
    OUT_ROOT="$SUBMIT_DIR"
    TEST_ARGS=""
fi
set_mode $MODE "$OUT_ROOT"
mkdir -p "$SHARED"

echo "Experiment: $SUBMIT_DIR ($MODE run)"
echo "RGI$RGI_VERSION region $OGGM_RGI_REG: L$FROM -> L$TO, chunk $CHUNK_IDX${TEST:+ (TEST)}"
echo "Shared dir for this run: $SHARED"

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

# Link www fmaussion data here to avoid useless downloads (the forcing)
mkdir -p "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de"
ln -s /home/www/fmaussion "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de/~fmaussion"

# Add other useful defaults
export LRU_MAXSIZE=1000

OGGM_OUTDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/out"
export OGGM_OUTDIR
echo "Output dir for this run: $OGGM_OUTDIR"

# The very first stage reads from the url; everything after it reads the
# directories the previous stage left in the shared folder. The url stays on
# as the fallback for summary files which are only carried forward.
if [ "$FROM" = "$START_LEVEL" ]; then
    SRC_ARGS="--start-base-url $START_URL"
else
    SRC_ARGS="--start-from-dir $SHARED --start-base-url $START_URL"
fi

# A stage ending at a half level (3a) is the per-glacier part, so it runs
# one chunk. A stage ending at a full level needs the whole region.
case $TO in
    *a) CHUNK_ARGS="--chunk-idx $CHUNK_IDX --chunk-size $CHUNK_SIZE" ;;
    *)  CHUNK_ARGS="" ;;
esac

# A temp bias run makes the temp bias file right after, in the same job
BORDER_DIR=`printf "b_%03d" "$BORDER"`
TB_INPUT="$OGGM_OUTDIR/RGI$RGI_VERSION/$BORDER_DIR/L3/summary"

# All commands in the EOF block run inside of the container
# Adjust container version to your needs, they are guaranteed to never change after their respective day has passed.
srun -n 1 -c "${SLURM_JOB_CPUS_PER_NODE}" singularity exec $CONTAINER bash -s <<EOF
  set -e
  # Setup a fake home dir inside of our workdir, so we don't clutter the actual shared homedir with potentially incompatible stuff.
  export HOME="$OGGM_WORKDIR/fake_home"
  mkdir "\$HOME"
  # The salem and OGGM sample data, so that importing them does not download
  # them from GitHub (which fails now and then). Both skip the download when
  # these exist. Update _sample_data/ when the OGGM or container version moves.
  mkdir "\$HOME/.salem_cache" "\$HOME/.oggm"
  ln -s $SAMPLE_DATA_DIR/salem-sample-data-* "\$HOME/.salem_cache/"
  ln -s $SAMPLE_DATA_DIR/oggm-sample-data-* "\$HOME/.oggm/"
  # Create a venv that _does_ use system-site-packages, since everything is already installed on the container.
  # We cannot work on the container itself, as the base system is immutable.
  python3 -m venv --system-site-packages "$OGGM_WORKDIR/oggm_env"
  source "$OGGM_WORKDIR/oggm_env/bin/activate"
  # Make sure latest pip is installed
  pip install --upgrade pip setuptools
  pip install pyarrow
  pip install --quiet --force-reinstall --no-deps netCDF4
  # Install OGGM at the given commit, then patch it if asked to
  pip install --no-deps "git+$OGGM_REPO@$OGGM_COMMIT"
  if [ -n "$OGGM_PATCH" ]; then
    # find_spec does not import oggm, which would print to stdout
    SITE=\$(python -c "import importlib.util as u, os; print(os.path.dirname(u.find_spec('oggm').submodule_search_locations[0]))")
    (cd "\$SITE" && git apply -p1 "$OGGM_PATCH")
    echo "Applied $OGGM_PATCH to \$SITE"
  fi
  # Increase number of allowed open file descriptors
  ulimit -n 65000
  # Copy credentials
  cp $NETRC ~/.netrc
  # The custom climate task
  export PYTHONPATH="$V8_DIR:\$PYTHONPATH"
  # params.cfg is relative to the experiment folder
  cd "$SUBMIT_DIR"
  # Finally, the run
  oggm_prepro \
    --map-border $BORDER --rgi-version $RGI_VERSION \
    --start-level $FROM --max-level $TO \
    $SRC_ARGS $CHUNK_ARGS $TEST_ARGS \
    --custom-climate-task-kwargs '$CLIMATE_KWARGS' \
    $PREPRO_OPTS
  if [ "$TEMP_BIAS_RUN" = "1" ]; then
    oggm_temp_bias --input "$TB_INPUT" \
                   --rgi-subregion $TB_SUBREGION \
                   --output-file "$OGGM_OUTDIR/temp_bias.csv"
  fi
EOF

# Write out
echo "Copying files..."
rsync -avh "$OGGM_OUTDIR/" "$SHARED/"

# L3a is scratch: once L3 is made from it, delete it (as OGGM's own
# run_prepro.sh). KEEP_L3A=true keeps it, e.g. to redo the Glen A calibration.
if [ "$FROM" = "3a" ] && [ "${KEEP_L3A:-false}" != "true" ]; then
    L3A_DIR="${SHARED:?}/RGI$RGI_VERSION/$BORDER_DIR/L3a"
    echo "Deleting the L3a scratch $L3A_DIR"
    rm -rf "$L3A_DIR"
fi

# Print a final message so you can actually see it being done in the output log.
echo "SLURM DONE"

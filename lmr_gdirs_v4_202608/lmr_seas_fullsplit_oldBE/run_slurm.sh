#!/bin/bash
#
#SBATCH --job-name=gdirs_mira
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=12:00:00 
#SBATCH --mail-user=fabien.maussion@uibk.ac.at
#SBATCH --qos=normal

# Abort whenever a single step fails. Without this, bash will just continue on errors.
set -e

# Current RGI region
OGGM_RGI_REG=`printf "%02d" $SLURM_ARRAY_TASK_ID`
export OGGM_RGI_REG
echo "RGI Region: $OGGM_RGI_REG"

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

# Link www fmaussion data here to avoid useless downloads
mkdir -p "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de"
ln -s /home/www/fmaussion "$OGGM_WORKDIR/cache/cluster.klima.uni-bremen.de/~fmaussion"

# Add other useful defaults
export LRU_MAXSIZE=1000

OGGM_OUTDIR="/work/$SLURM_JOB_USER/$SLURM_JOB_ID/out"
export OGGM_OUTDIR
echo "Output dir for this run: $OGGM_OUTDIR"

# Copy netrc file
cp /home/users/fmaussion/.netrc "$OGGM_WORKDIR/.netrc"

# All commands in the EOF block run inside of the container
# Adjust container version to your needs, they are guaranteed to never change after their respective day has passed.
singularity exec /home/users/fmaussion/images/oggm_v163.sif bash -s <<EOF
  set -e
  # Setup a fake home dir inside of our workdir, so we don't clutter the actual shared homedir with potentially incompatible stuff.
  export HOME="$OGGM_WORKDIR/fake_home"
  mkdir "\$HOME"
  # Create a venv that _does_ use system-site-packages, since everything is already installed on the container.
  # We cannot work on the container itself, as the base system is immutable.
  python3 -m venv --system-site-packages "$OGGM_WORKDIR/oggm_env"
  source "$OGGM_WORKDIR/oggm_env/bin/activate"
  # Make sure latest pip is installed
  pip install --upgrade pip setuptools
  # OPTIONAL: install OGGM latest
  pip install --no-deps "git+https://github.com/fmaussion/oggm.git@7a50398b198fa4f0ee0769c183ae97248ce10e06"
  pip install pyarrow
  # Increase number of allowed open file descriptors
  ulimit -n 65000
  # Move netrc
  echo "Copying netrc..."
  cp /home/users/fmaussion/.netrc "$OGGM_WORKDIR/fake_home/.netrc"
  export PYTHONPATH="/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v4_202608:$PYTHONPATH"
  # Finally, the run
  oggm_prepro \
    --map-border 160 \
    --rgi-version 62 \
    --start-level 2 \
    --logging-level DEBUG \
    --start-base-url https://cluster.klima.uni-bremen.de/~oggm/gdirs/oggm_v1.6/L1-L2_files/2025.6/elev_bands/ \
    --inversion-volume-dataset consensus \
    --custom-climate-task lmr_forcing:process_mira_data \
    --custom-climate-task-kwargs '{"lmr_server": "https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/data/unstacked/lmr_seas_fullsplit_oldBE/"}' \
    --params-file params.cfg \
    --temp-bias-file-path https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/lmr_gdirs_v4_202608/lmr_seas_fullsplit_oldBE/temp_bias_decision/temp_bias_v2026.1.csv \
    $@
EOF

# Write out
echo "Copying files..."
rsync -avh "$OGGM_OUTDIR/RGI62/" RGI62
# rsync -avzh "$OGGM_WORKDIR/cache/" cache


# Print a final message so you can actually see it being done in the output log.
echo "SLURM DONE"

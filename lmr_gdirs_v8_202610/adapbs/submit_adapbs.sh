#!/bin/bash
# Build an AdaPBS L4 delta level on a v8 experiment's L3 (see build_adapbs.py
# and README.md).
#
#   ./submit_adapbs.sh <v8 exp> <AdaPBS tag> <name> [--test]
#   e.g. ./submit_adapbs.sh pf3.5_mf5_lam12 region_v8_pf35 pf3.5_mf5_lam12_adapbs
#
#   --test     chunk 8, 4 WGMS glaciers incl. HEF, into test_run/<name>/, then
#              check_adapbs.py (rerun of the selected set == the stored run)
#   TASKS=ids  resubmit these chunks only
#   AFTER=jid  start only after job jid (the AdaPBS calibration array) ended OK
#              (the calibration must be complete: a missing glacier would get
#              the static parameters, flagged fallback_static)
#
# The calibration is read from adapbs/out_<tag>/<RGI>_<tag>.nc.
# Output tree: adapbs/<name>/RGI62/b_<border>/L4/ (read with
# init_glacier_directories(from_prepro_level=4, prepro_base_url=<its url>))
# and adapbs/<name>/summary/adapbs_params_chunk###.csv.
set -e

HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../common.sh"

if [ -z "$3" ]; then
    echo "Usage: $0 <v8 exp> <AdaPBS tag> <name> [--test]" >&2
    exit 1
fi
EXP=$1; TAG=$2; NAME=$3; TEST=$4
export AB_EXP_DIR=$V8_EXPS_DIR/$EXP
BDIR=$(source "$AB_EXP_DIR/config.sh"; printf "b_%03d" "$BORDER")
[ -d "$AB_EXP_DIR/RGI62/$BDIR/L3" ] || { echo "ERROR: no gdirs $AB_EXP_DIR/RGI62/$BDIR/L3" >&2; exit 1; }
export AB_CALIB_DIR=/home/www/fmaussion/runs/lmr_2025/adapbs/out_$TAG
export AB_CALIB_TAG=$TAG
[ -d "$AB_CALIB_DIR" ] || { echo "ERROR: no $AB_CALIB_DIR" >&2; exit 1; }
export AB_GDIR_URL="$V8_EXPS_URL/$EXP/"
export AB_CHUNK_SIZE=100
N_CHUNKS=40
TIME=01:00:00

if [ "$TEST" = "--test" ]; then
    TREE=$HERE/test_run/$NAME; LOGDIR=$HERE/_logs_test/$NAME
    export AB_TEST_IDS="RGI60-11.00897 RGI60-11.00804 RGI60-11.00843 RGI60-11.00892"
    ARRAY=8; CHECK=check
    export AB_TREE_URL="${V8_EXPS_URL%/exps}/adapbs/test_run/$NAME/"
else
    TREE=$HERE/$NAME; LOGDIR=$HERE/_logs/$NAME
    ARRAY=${TASKS:-0-$((N_CHUNKS - 1))}; CHECK=
    export AB_TREE_URL="${V8_EXPS_URL%/exps}/adapbs/$NAME/"
fi
mkdir -p "$TREE" "$LOGDIR"

echo "------------------------------------------------------------------"
echo "  tree          $TREE (L4, parent $AB_GDIR_URL L3)"
echo "  calibration   $AB_CALIB_DIR ($(ls $AB_CALIB_DIR/*_$TAG.nc 2>/dev/null | wc -l) glaciers)"
echo "  tasks         $ARRAY${AB_TEST_IDS:+ (test: $AB_TEST_IDS)}"
echo "------------------------------------------------------------------"

jid=$(sbatch --parsable --job-name="ab_${NAME}" --array=$ARRAY ${AFTER:+--dependency=afterok:$AFTER} \
             --cpus-per-task=4 --time=$TIME \
             --mail-user=$MAIL --export=ALL \
             --output="$LOGDIR/run_%A_%a.out" \
             "$HERE/run_adapbs_slurm.sh" "$TREE" $CHECK)
echo "$NAME: $jid"

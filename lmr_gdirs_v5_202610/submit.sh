#!/bin/bash
# Submit one v5 experiment: its temp bias run, then its build.
#
#   ./submit.sh exps/mf7              # temp bias run, then the build after it
#   ./submit.sh exps/mf7 --test       # smoke test of exactly this config
#   ONLY=tb ./submit.sh exps/mf7      # just the temp bias run
#   ONLY=build ./submit.sh exps/mf7   # just the build (needs temp_bias.csv)
#
# Both runs come from <exp>/config.sh and <exp>/params.cfg (see set_mode in
# common.sh), so they cannot disagree:
#
#   tb      START -> 3    region    temp_melt, L3 statistics only, then
#                                   oggm_temp_bias -> <exp>/temp_bias/temp_bias.csv
#   build   START -> 3a   chunked   climate, mass balance calibration
#           3a    -> 3    region    Glen A calibration, inversion, L3 summaries
#
# Read <exp>/temp_bias/temp_bias_summary.txt. Once the build is done,
# <exp>/RGI62/b_160/L3a is scratch and can be deleted.
#
# AFTER=<jobid> makes the first job wait for that job.
#
# Recovery, for when some build chunks failed:
#
#   ONLY=build STAGE=1 CHUNKS=0,2 ./submit.sh exps/mf7   # redo those chunks
#   ONLY=build STAGE=2 ./submit.sh exps/mf7              # then the inversion
set -e

HERE=$(cd "$(dirname "$0")" && pwd)

if [ -z "$1" ] || [ ! -f "$1/config.sh" ]; then
    echo "Usage: $0 <experiment folder> [--test]   (no config.sh in '$1')" >&2
    exit 1
fi
EXP_DIR=$(cd "$1" && pwd)
shift
source "$EXP_DIR/config.sh"

TEST=""
LOGDIR=_logs
OUT_ROOT=$EXP_DIR
if [ "$1" = "--test" ]; then
    TEST=test
    LOGDIR=_logs_test
    OUT_ROOT=$EXP_DIR/test_run
    CPUS_CHUNK=4  ; TIME_CHUNK=01:00:00
    CPUS_REGION=4 ; TIME_REGION=01:00:00
fi

case "${ONLY:-all}" in
    all)   MODES="tb build" ;;
    tb)    MODES="tb" ;;
    build) MODES="build" ;;
    *) echo "ONLY must be tb or build" >&2; exit 1 ;;
esac

case "$START_LEVEL" in
    1|2) ;;
    *) echo "config.sh: START_LEVEL must be 1 or 2" >&2; exit 1 ;;
esac

if [ "$MODES" = "build" ] && [ -z "$AFTER" ]; then
    set_mode build "$OUT_ROOT"
    if [ ! -f "$TEMP_BIAS_FILE" ]; then
        echo "ERROR: no temp bias file: $TEMP_BIAS_FILE" >&2
        echo "  Run the temp bias run first (ONLY=tb), or set AFTER=<jobid>." >&2
        exit 1
    fi
fi

# Number of chunks per RGI region, one column per region 01..19. Regenerate
# with:  oggm_prepro_chunks --recompute --csv
CHUNKS_62_1000="28 19  5  8 21  1  2  4  2  6  4  2 55 28 14  3 16  4  3"
CHUNKS_62_100="272 189 46 75 203  6 17 35 11 52 40 19 545 280 132 30 160 36 28"
case "$RGI_VERSION:$CHUNK_SIZE" in
    62:1000)  ROW="$CHUNKS_62_1000" ;;
    62:100)   ROW="$CHUNKS_62_100"  ;;
    *) echo "no chunk counts for RGI_VERSION=$RGI_VERSION CHUNK_SIZE=$CHUNK_SIZE" >&2
       exit 1 ;;
esac
pad () { printf "%02d" "$((10#$1))"; }
n_chunks () { echo $ROW | awk -v i="$((10#$1))" '{print $i}'; }

# ---------------------------------------------------------------- show & check
BORDER_DIR=$(printf "b_%03d" "$BORDER")
SRC="${START_URL%/}/RGI$RGI_VERSION/$BORDER_DIR/L$START_LEVEL/"

echo "------------------------------------------------------------------"
if [ -n "$TEST" ]; then
    echo "  *** TEST RUN: $TEST_IDS"
    echo "  *** output in test_run/, logs in $LOGDIR/ ***"
fi
echo "  experiment    $EXP_DIR"
echo "  runs          $MODES"
echo "  RGI version   $RGI_VERSION            border    $BORDER    levels $START_LEVEL -> $END_LEVEL"
echo "  oggm commit   $OGGM_COMMIT${OGGM_PATCH:+ + $(basename $OGGM_PATCH)}"
echo "  params.cfg    $(grep -v '^#' "$EXP_DIR/params.cfg" | grep . | tr '\n' ';' | tr -s ' ')"
echo "  source        $SRC"
for m in $MODES; do
    set_mode $m "$OUT_ROOT"
    echo "  $m opts $(echo $PREPRO_OPTS | tr -s ' ')"
done
[ -n "$AFTER" ] && echo "  after job     $AFTER"
echo "------------------------------------------------------------------"

if command -v curl >/dev/null 2>&1; then
    if ! curl -sfI --max-time 30 "$SRC" >/dev/null; then
        echo "ERROR: the source above does not exist." >&2
        exit 1
    fi
fi

# ------------------------------------------------------------------- submit
# sbatch from the experiment folder: that makes it SLURM_SUBMIT_DIR, which is
# where run_prepro.sh reads config.sh and params.cfg from
cd "$EXP_DIR"
for R in $RGI_REGIONS; do
    REG=$(pad $R)
    N=$(n_chunks $REG)
    ARRAY=${CHUNKS:-0-$(( N - 1 ))}
    mkdir -p "$LOGDIR/$REG"

    dep=""
    [ -n "$AFTER" ] && dep="--dependency=afterok:$AFTER"
    line="region $REG ($N chunks):"
    for m in $MODES; do
        if [ $m = tb ]; then
            PAIRS="$START_LEVEL:3"
        else
            PAIRS="$START_LEVEL:3a 3a:$END_LEVEL"
        fi
        i=0
        for p in $PAIRS; do
            i=$(( i + 1 ))
            from=${p%%:*}; to=${p##*:}
            if [ -n "$STAGE" ] && [ "$STAGE" != "$i" ]; then continue; fi

            name="${JOB_TAG}_${REG}_${m}${i}"
            case $to in
                *a) jid=$(sbatch --parsable --job-name="$name" \
                                 --array=$ARRAY \
                                 --cpus-per-task=$CPUS_CHUNK --time=$TIME_CHUNK \
                                 --mail-user=$MAIL $dep --kill-on-invalid-dep=yes \
                                 --output="$LOGDIR/$REG/${m}${i}_${from}-${to}_%A_%a.out" \
                                 "$HERE/run_prepro.sh" $from $to $REG $CHUNK_SIZE "$TEST" $m) ;;
                *)  jid=$(sbatch --parsable --job-name="$name" \
                                 --cpus-per-task=$CPUS_REGION --time=$TIME_REGION \
                                 --mail-user=$MAIL $dep --kill-on-invalid-dep=yes \
                                 --output="$LOGDIR/$REG/${m}${i}_${from}-${to}_%j.out" \
                                 "$HERE/run_prepro.sh" $from $to $REG $CHUNK_SIZE "$TEST" $m) ;;
            esac
            dep="--dependency=afterok:$jid"
            line="$line  $m$i($from->$to)=$jid"
        done
    done
    echo "$line"
done

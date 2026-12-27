#!/bin/bash
# Submit the gdirs of one v7 experiment: temp bias run -> build, each stage
# waiting for the previous one (afterok). The last line printed ends with the
# id of the last job: the runs from these gdirs (../round5/submit.sh) can
# wait for it with AFTER=<jobid>.
#
#   ./submit.sh exps/<exp>              # both
#   ./submit.sh exps/<exp> --test       # smoke test, 4 glaciers, into test_run/
#   ONLY=tb ./submit.sh exps/<exp>      # one stage only: tb or build
#   AFTER=<jobid> ./submit.sh ...       # the first job waits for that job
#
#   tb      START -> 3    region    temp_melt, L3 statistics only, then
#                                   oggm_temp_bias -> <exp>/temp_bias/temp_bias.csv
#   build   1     -> 2    region    (START_LEVEL 1 only) flowlines, with
#                                   the new trapezoid_lambdas
#           2     -> 3a   chunked   climate, mass balance calibration
#           3a    -> 3    region    Glen A calibration, inversion, L3 summaries
#           (this OGGM only allows chunks for 2->3a and 3->4a, so v5's
#           chunked 1->3a is split in two)
#
# Recovery:
#   (build stages, START_LEVEL 1: 1 = 1->2, 2 = 2->3a, 3 = 3a->3)
#   ONLY=build STAGE=2 CHUNKS=0,2 ./submit.sh exps/<exp>   # redo build chunks
#   ONLY=build STAGE=3 ./submit.sh exps/<exp>              # then the inversion
set -e

HERE=$(cd "$(dirname "$0")" && pwd)

if [ -z "$1" ] || [ ! -f "$1/config.sh" ]; then
    echo "Usage: $0 <experiment folder> [--test]   (no config.sh in '$1')" >&2
    exit 1
fi
EXP_DIR=$(cd "$1" && pwd)
EXP=$(basename "$EXP_DIR")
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
    tb|build) MODES="$ONLY" ;;
    *) echo "ONLY must be tb or build" >&2; exit 1 ;;
esac

case "$START_LEVEL" in
    1|2) ;;
    *) echo "config.sh: START_LEVEL must be 1 or 2" >&2; exit 1 ;;
esac

if [ -z "$AFTER" ]; then
    set_mode build "$OUT_ROOT"
    case "$MODES" in
        build*) [ -f "$TEMP_BIAS_FILE" ] || {
            echo "ERROR: no temp bias file: $TEMP_BIAS_FILE (ONLY=tb first, or AFTER=<jobid>)" >&2
            exit 1; } ;;
    esac
fi

# Number of chunks of 1000 in region 11 (oggm_prepro_chunks)
N_CHUNKS_1000=4

BORDER_DIR=$(printf "b_%03d" "$BORDER")
SRC="${START_URL%/}/RGI$RGI_VERSION/$BORDER_DIR/L$START_LEVEL/"

echo "------------------------------------------------------------------"
if [ -n "$TEST" ]; then
    echo "  *** TEST RUN: $TEST_IDS"
    echo "  *** output in test_run/, logs in $LOGDIR/ ***"
fi
echo "  experiment    $EXP_DIR"
echo "  stages        $MODES"
echo "  forcing       ens$(printf %03d $ENS_MEMBER): T $TEMP_ROUND, P + elev $PRCP_ROUND"
echo "  inversion     $INV_VOLUME"
echo "  RGI version   $RGI_VERSION            border    $BORDER    levels $START_LEVEL -> $END_LEVEL"
echo "  oggm          $OGGM_REPO@$OGGM_COMMIT${OGGM_PATCH:+ + $(basename $OGGM_PATCH)}"
echo "  params.cfg    $(grep -v '^#' "$EXP_DIR/params.cfg" | grep . | tr '\n' ';' | tr -s ' ')"
echo "  source        $SRC"
for m in $MODES; do
    case $m in tb|build) set_mode $m "$OUT_ROOT"
                         echo "  $m opts $(echo $PREPRO_OPTS | tr -s ' ')" ;; esac
done
[ -n "$AFTER" ] && echo "  after job     $AFTER"
echo "------------------------------------------------------------------"

if ! curl -sfI --max-time 30 "$SRC" >/dev/null; then
    echo "ERROR: the source above does not exist." >&2
    exit 1
fi
M=$(printf "%03d" "$ENS_MEMBER")
for p in $DATA_DIR/$TEMP_ROUND/ensemble/tp_monthly_ens$M.nc \
         $DATA_DIR/$PRCP_ROUND/ensemble/p_monthly_ens$M.nc \
         $DATA_DIR/$PRCP_ROUND/elev.nc; do
    [ -e "$p" ] || { echo "ERROR: missing forcing file $p" >&2; exit 1; }
done

# sbatch from the experiment folder: that makes it SLURM_SUBMIT_DIR, which is
# where run_prepro.sh reads config.sh and params.cfg from
cd "$EXP_DIR"
REG=11
mkdir -p "$LOGDIR/$REG"
dep=""
[ -n "$AFTER" ] && dep="--dependency=afterok:$AFTER"
line="$EXP:"
for m in $MODES; do
    case $m in
    tb|build)
        if [ $m = tb ]; then
            PAIRS="$START_LEVEL:3"
        elif [ "$START_LEVEL" = 1 ]; then
            PAIRS="1:2 2:3a 3a:$END_LEVEL"
        else
            PAIRS="2:3a 3a:$END_LEVEL"
        fi
        i=0
        for p in $PAIRS; do
            i=$(( i + 1 ))
            from=${p%%:*}; to=${p##*:}
            if [ -n "$STAGE" ] && [ "$STAGE" != "$i" ]; then continue; fi
            name="${JOB_TAG}_${m}${i}"
            case $to in
                *a) jid=$(sbatch --parsable --job-name="$name" \
                                 --array=${CHUNKS:-0-$(( N_CHUNKS_1000 - 1 ))} \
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
        done ;;
    esac
done
echo "$line"

# ============================================================================
#  SHARED SETTINGS OF ALL THE V5 RUNS.
#
#  Sourced first thing by every exps/*/config.sh. Anything which is the same
#  for all experiments lives here, so that the experiment configs only show
#  their deltas from the default.
#
#  Each experiment is TWO runs, made from the same config.sh and params.cfg
#  (see set_mode below), so that they cannot disagree:
#    tb     the temp bias run (temp_melt, L3 statistics only), followed by
#           oggm_temp_bias -> <exp>/temp_bias/temp_bias.csv
#    build  the gdirs (informed_threestep), with that file -> <exp>/RGI62/
# ============================================================================

V5_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610

# ------------------------------- the science -------------------------------

RGI_VERSION=62
RGI_REGIONS=11           # the LMR grid only covers the Alps (11-01)

# Forcing: lmr_seas_fullsplit_oldBE, HIST realisation ens183. Temperature
# from the HIST file in HIST_DIR, precipitation from the matching ensemble
# member. HIST_DIR can be overridden in an experiment's config.sh:
#   jjas_hists_v20261001     the first 6 HISTs (JJAS anomalies; misnamed
#                            monthly_hists_v20261001 until 2026-10-05), with
#                            a climatological-offset bug in 1850-1899. All
#                            the experiments built before 2026-10-05.
#   jjas_hists_v20261005     the fix, JJAS anomalies after 1850
#   monthly_hists_v20261005  the fix, monthly anomalies after 1850
# CLIMATE_KWARGS is built in set_mode (below), i.e. after config.sh.
LMR_URL=https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/data/unstacked/lmr_seas_fullsplit_oldBE
CLIMATE_TASK=lmr_forcing:process_mira_data
HIST_DIR=jjas_hists_v20261001

# The L1-L2 trees we start from
URL_ELEV_BANDS=https://cluster.klima.uni-bremen.de/~oggm/gdirs/oggm_v1.6/L1-L2_files/2025.6/elev_bands/
URL_CENTERLINES=https://cluster.klima.uni-bremen.de/~oggm/gdirs/oggm_v1.6/L1-L2_files/2025.6/centerlines/

# Passed to oggm_prepro by every run, temp bias or build. Same as v4.
COMMON_OPTS="--custom-climate-task $CLIMATE_TASK"

# The reference volume the inversion is calibrated to: consensus (as v4) or
# iceboost. An experiment's config.sh can override it.
INV_VOLUME=consensus

# Both runs of an experiment use the same border, and the gdirs stop at L3
BORDER=160
END_LEVEL=3

# Like the v4 notebook, only 11-01 goes into the temp bias file: 11-02 is
# outside the LMR grid.
TB_SUBREGION=11-01

# Sets what one of the two runs of an experiment needs. Called by submit.sh
# and run_prepro.sh, after config.sh.
#   $1   tb or build
#   $2   the experiment's output root (<exp>, or <exp>/test_run for --test)
# Sets SHARED (where this run reads and writes its gdirs), TEMP_BIAS_FILE,
# TEMP_BIAS_RUN and PREPRO_OPTS.
set_mode () {
    CLIMATE_KWARGS="{\"server\": \"$LMR_URL\", \"ens_member\": 183, \"temp_var\": \"tp_monthly\", \"temp_server\": \"$LMR_URL/$HIST_DIR\"}"
    TEMP_BIAS_FILE=$2/temp_bias/temp_bias.csv
    case $1 in
        tb)
            TEMP_BIAS_RUN=1
            SHARED=$2/temp_bias
            PREPRO_OPTS="$COMMON_OPTS $GEOM_OPT --params-file params.cfg \
                         --mb-calibration-strategy temp_melt --temp-bias-run" ;;
        build)
            TEMP_BIAS_RUN=0
            SHARED=$2
            PREPRO_OPTS="$COMMON_OPTS $GEOM_OPT --params-file params.cfg \
                         --inversion-volume-dataset $INV_VOLUME \
                         --mb-calibration-strategy informed_threestep \
                         --temp-bias-file-path $TEMP_BIAS_FILE" ;;
        *)
            echo "set_mode: tb or build, not '$1'" >&2; return 1 ;;
    esac
}

# ------------------------------ how it runs --------------------------------

# Upstream master as of 2026-10-03, PLUS the patch below: upstream refuses a
# preset prcp_fac with informed_threestep. The patch (same as the
# fmaussion/oggm@7a50398 used in v4, ported to the gdir.settings API) uses the
# preset value instead of decide_winter_precip_factor(), still +-20%.
OGGM_COMMIT=e62389d49917b0b8b52e9743419db70f608eccd5
OGGM_REPO=https://github.com/OGGM/oggm.git
OGGM_PATCH=$V5_DIR/oggm_informed_fixed_prcp_fac.patch   # empty: no patch
CONTAINER=/home/users/fmaussion/images/oggm_v163.sif
NETRC=/home/users/fmaussion/.netrc
MAIL=fabien.maussion@uibk.ac.at

# Region 11 is 3927 glaciers: 4 chunks of 1000. A temp bias run takes ~6
# minutes, a build ~3 minutes per chunk + ~10 minutes for the inversion.
CHUNK_SIZE=1000
CPUS_CHUNK=32  ; TIME_CHUNK=04:00:00
CPUS_REGION=32 ; TIME_REGION=04:00:00

# Test glaciers (--test): all in 11-01, one per chunk of 1000. The default
# random pick can land in 11-02, which is outside the LMR grid.
TEST_IDS="RGI60-11.00897 RGI60-11.01450 RGI60-11.02704 RGI60-11.03638"

# ============================================================================
#  SHARED SETTINGS OF ALL THE V6 RUNS.
#
#  Sourced first thing by every exps/*/config.sh. Same system as v5 (see
#  ../lmr_gdirs_v5_202610/README.md). Each experiment is two runs:
#    tb     the temp bias run (temp_melt, L3 statistics only), followed by
#           oggm_temp_bias -> <exp>/temp_bias/temp_bias.csv
#    build  the gdirs (informed_threestep), with that file -> <exp>/RGI62/
#  The runs from these gdirs (dynamic melt_f calibration, historical run)
#  are in ../round4a.
# ============================================================================

V6_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v6_202610
V6_EXPS_DIR=$V6_DIR/exps
V6_EXPS_URL=https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/lmr_gdirs_v6_202610/exps

# ------------------------------- the science -------------------------------

RGI_VERSION=62
RGI_REGIONS=11           # the forcing grid only covers the Alps (11-01)

# Forcing: one folder of data/unstacked per experiment (FORCING_DIR, set in
# config.sh), with tp_monthly.nc, p_monthly.nc and elev.nc (the non-ensemble
# path of lmr_forcing.process_mira_data). The be_lmr21_* folders are built by
# climate_analysis/build_be_lmr_forcing.py.
DATA_URL=https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/data/unstacked
CLIMATE_TASK=lmr_forcing:process_mira_data

# The L1-L2 trees we start from
URL_ELEV_BANDS=https://cluster.klima.uni-bremen.de/~oggm/gdirs/oggm_v1.6/L1-L2_files/2025.6/elev_bands/

COMMON_OPTS="--custom-climate-task $CLIMATE_TASK"

# The reference volume the inversion is calibrated to
INV_VOLUME=consensus

# Both runs of an experiment use the same border, and the gdirs stop at L3
BORDER=160
END_LEVEL=3

# Only 11-01 goes into the temp bias file: 11-02 is outside the forcing grid
TB_SUBREGION=11-01

# Sets what one of the runs of an experiment needs. Called by submit.sh and
# run_prepro.sh, after config.sh.
#   $1   tb or build
#   $2   the experiment's output root (<exp>, or <exp>/test_run for --test)
set_mode () {
    CLIMATE_KWARGS="{\"server\": \"$DATA_URL/$FORCING_DIR\"}"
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

# fmaussion/oggm branch dynbugpotential (upstream master 09209f0 + fixes of
# run_dynamic_melt_f_calibration: max step uses the farther melt_f bound,
# the second guess goes in the right direction, bisection when the spline
# repeats a guess, stop reason stored). Upstream master already has the
# preset prcp_fac with informed_threestep, so no patch.
OGGM_COMMIT=80039cc98cdd0cacd95a6a0509dce2f2316eec19
OGGM_REPO=https://github.com/fmaussion/oggm.git
OGGM_PATCH=
CONTAINER=/home/users/fmaussion/images/oggm_v163.sif
NETRC=/home/users/fmaussion/.netrc
MAIL=fabien.maussion@uibk.ac.at
# salem + OGGM sample data (same SAMPLE_DATA_COMMIT as v5's OGGM)
SAMPLE_DATA_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/_sample_data

CHUNK_SIZE=1000
CPUS_CHUNK=32  ; TIME_CHUNK=04:00:00
CPUS_REGION=32 ; TIME_REGION=04:00:00

# Test glaciers (--test): all in 11-01, one per chunk of 1000
TEST_IDS="RGI60-11.00897 RGI60-11.01450 RGI60-11.02704 RGI60-11.03638"

# ============================================================================
#  SHARED SETTINGS OF ALL THE V8 RUNS.
#
#  Sourced first thing by every exps/*/config.sh. Same system as v6 (see
#  ../lmr_gdirs_v6_202610/README.md). Each experiment is two runs:
#    tb     the temp bias run (temp_melt, L3 statistics only), followed by
#           oggm_temp_bias -> <exp>/temp_bias/temp_bias.csv
#    build  the gdirs (informed_threestep), with that file -> <exp>/RGI62/
#  v8 = v7 with LAPrec-based precipitation (static calibration only, for now).
# ============================================================================

V8_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v8_202610
V8_EXPS_DIR=$V8_DIR/exps
V8_EXPS_URL=https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/lmr_gdirs_v8_202610/exps

# ------------------------------- the science -------------------------------

RGI_VERSION=62
RGI_REGIONS=11           # the forcing grid only covers the Alps (11-01)

# Forcing: HIST member ENS_MEMBER. The ensemble path of
# lmr_forcing.process_mira_data, all three from one folder made by
# data/build_laprec_precip.py:
#   temperature   ensemble/tp_monthly_ens###.nc  (-> Mira's BE_on_all strand)
#   precipitation ensemble/p_monthly_ens###.nc   (LAPrec from 1900, ERA5
#                 2024-2025, resampled LAPrec years before 1900; see
#                 data/laprec_generator.py)
#   elevation     elev.nc                        (-> oldBE)
DATA_URL=https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/data/unstacked
DATA_DIR=/home/www/fmaussion/runs/lmr_2025/data/unstacked
TEMP_ROUND=lmr_BE_on_all_laprec_v20261031
PRCP_ROUND=lmr_BE_on_all_laprec_v20261031
ENS_MEMBER=10
CLIMATE_TASK=lmr_forcing:process_mira_data

# The L2 trees we start from: OGGM's incremental (delta) trees, which hold
# only what each level changed. Our L3 is again a delta against them, and
# names them as its parents: reading it pulls L1 + L2 from these trees.
# trapezoid_lambdas is NOT stored in the gdirs: params.cfg must set it again.
URL_INCR=https://cluster.klima.uni-bremen.de/~oggm/gdirs/oggm_v1.7a/tests_incr/default_dx
URL_LAM8=$URL_INCR/elev_bands_lambda8/
URL_LAM12=$URL_INCR/elev_bands_lambda12/

COMMON_OPTS="--custom-climate-task $CLIMATE_TASK"

# The reference volume the inversion is calibrated to (config.sh may override)
INV_VOLUME=consensus

# Both runs of an experiment use the same border, and the gdirs stop at L3
BORDER=240
END_LEVEL=3

# Only 11-01 goes into the temp bias file: 11-02 is outside the forcing grid
TB_SUBREGION=11-01

# Sets what one of the runs of an experiment needs. Called by submit.sh and
# run_prepro.sh, after config.sh.
#   $1   tb or build
#   $2   the experiment's output root (<exp>, or <exp>/test_run for --test)
set_mode () {
    CLIMATE_KWARGS="{\"server\": \"$DATA_URL/$PRCP_ROUND\", \"temp_server\": \"$DATA_URL/$TEMP_ROUND\", \"ens_member\": $ENS_MEMBER}"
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

# OGGM master: incremental gdirs (#1951), the dynamic melt_f calibration
# fixes of v6's fmaussion/oggm@80039cc (#2005), rounded DEMs (#2014).
# Needs python >= 3.12 (the v163 container has 3.13).
OGGM_COMMIT=5e9f1332baf3b4d0ed1ac930a562974b7b3bcd10
OGGM_REPO=https://github.com/OGGM/oggm.git
OGGM_PATCH=
CONTAINER=/home/users/fmaussion/images/oggm_v163.sif
NETRC=/home/users/fmaussion/.netrc
MAIL=fabien.maussion@uibk.ac.at
# salem + OGGM sample data (master still uses SAMPLE_DATA_COMMIT ae1dfa73)
SAMPLE_DATA_DIR=/home/www/fmaussion/runs/lmr_2025/lmr_gdirs_v5_202610/_sample_data

CHUNK_SIZE=1000
CPUS_CHUNK=32  ; TIME_CHUNK=04:00:00
CPUS_REGION=32 ; TIME_REGION=04:00:00

# The L3a scratch is deleted once L3 is made from it (as OGGM's own
# run_prepro.sh). KEEP_L3A=true keeps it.
KEEP_L3A=false

# Test glaciers (--test): all in 11-01, one per chunk of 1000
TEST_IDS="RGI60-11.00897 RGI60-11.01450 RGI60-11.02704 RGI60-11.03638"

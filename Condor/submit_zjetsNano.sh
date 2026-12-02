#!/bin/bash
# HTCondor submission script for Z+jets PU NanoAOD jobs (step 5 of
# ZJets_PU_Resolution_Study_TODO.md). One job per input AODSIM file
# (step 4's output).
#
# Usage:
#   bash submit_zjetsNano.sh [-t] <input_files.txt> <output_dir>
#
# Options:
#   -t   Test mode: submit only the first job in the input list
#
# input_files.txt here should list step 4's AODSIM output files directly
# (e.g. ls /eos/user/g/gkopp/PF_ZJetsPU/reco_nominal/*.root), not the
# Wisconsin GEN-SIM-RAW files used for step 4.
#
# Memory/runtime below are starting guesses (PAT/NANO slims already-
# reconstructed content, generally much lighter than RECO) — run -t first
# and check actual usage before trusting these for the full batch, same
# discipline as submit_zjetsReco.sh.

TEST_MODE=0
if [[ "$1" == "-t" ]]; then
    TEST_MODE=1
    shift
fi

INPUT_LIST=$1
OUTPUT_DIR=$2

if [ -z "${INPUT_LIST}" ] || [ -z "${OUTPUT_DIR}" ]; then
    echo "Usage: $0 [-t] <input_files.txt> <output_dir>"
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WRAPPER="${SCRIPT_DIR}/run_zjetsNano_job.sh"
LOG_DIR="${SCRIPT_DIR}/logs"

if [ ! -f "${INPUT_LIST}" ]; then
    echo "ERROR: Input file list not found: ${INPUT_LIST}"
    exit 1
fi

if [ ! -f "${WRAPPER}" ]; then
    echo "ERROR: Wrapper script not found: ${WRAPPER}"
    exit 1
fi

mkdir -p "${OUTPUT_DIR}"
mkdir -p "${LOG_DIR}"

# Always strip comments/blank lines — a bug here previously submitted raw
# comment lines as literal (bogus) inputFile values, which also shifted
# every real job's $(ProcId) away from its input file's own job index.
SUBMIT_LIST=$(mktemp)
grep -v '^\s*#' "${INPUT_LIST}" | grep -v '^\s*$' > "${SUBMIT_LIST}"
if [ ${TEST_MODE} -eq 1 ]; then
    head -1 "${SUBMIT_LIST}" > "${SUBMIT_LIST}.tmp"
    mv "${SUBMIT_LIST}.tmp" "${SUBMIT_LIST}"
fi

N_JOBS=$(wc -l < "${SUBMIT_LIST}")

echo "Input file list : ${INPUT_LIST}"
echo "Output directory: ${OUTPUT_DIR}"
echo "Logs directory  : ${LOG_DIR}"
[ ${TEST_MODE} -eq 1 ] && echo "TEST MODE: submitting first job only"
echo "Jobs to submit  : ${N_JOBS}"
echo ""

# Input here is CERN-local EOS (step 4's own output), not a remote WLCG
# site like step 4's Wisconsin reads — proxy likely isn't strictly needed,
# but included for consistency/robustness in case that ever changes.
# Same fix as submit_zjetsReco.sh: use_x509userproxy=True proved unreliable
# in practice (failed reading a /tmp proxy at transfer time) — copy to a
# persistent location and ship it explicitly via transfer_input_files.
echo "Checking for a valid grid proxy..."
CURRENT_PROXY=$(voms-proxy-info --path 2>/dev/null)
if [ -z "${CURRENT_PROXY}" ] || ! voms-proxy-info --exists 2>/dev/null; then
    echo "ERROR: no valid grid proxy found. Run:"
    echo "  voms-proxy-init --rfc --voms cms --valid 172:00"
    echo "before submitting."
    exit 1
fi

PERSISTENT_PROXY_DIR="${HOME}/private"
mkdir -p "${PERSISTENT_PROXY_DIR}"
chmod 700 "${PERSISTENT_PROXY_DIR}"
PROXY_BASENAME="$(basename "${CURRENT_PROXY}")"
PERSISTENT_PROXY="${PERSISTENT_PROXY_DIR}/${PROXY_BASENAME}"
cp -f "${CURRENT_PROXY}" "${PERSISTENT_PROXY}"
chmod 600 "${PERSISTENT_PROXY}"
echo "Proxy copied to persistent location: ${PERSISTENT_PROXY}"

condor_submit -terse - << EOF
universe              = vanilla
executable            = ${WRAPPER}
arguments             = \$(inputFile) \$(ProcId) ${OUTPUT_DIR} ${PROXY_BASENAME}
output                = ${LOG_DIR}/zjetsNano_job_\$(ProcId).out
error                 = ${LOG_DIR}/zjetsNano_job_\$(ProcId).err
log                   = ${LOG_DIR}/zjetsNano_condor.log
transfer_input_files  = ${PERSISTENT_PROXY}
+JobFlavour           = "longlunch"
request_memory        = 3000
request_cpus          = 1
request_disk          = 20000000
should_transfer_files = YES
transfer_output_files = ""
queue inputFile from ${SUBMIT_LIST}
EOF

rm -f "${SUBMIT_LIST}"

echo ""
echo "Submitted ${N_JOBS} jobs."
echo "Monitor with:  condor_q"
echo "Cancel all:    condor_rm <clusterID>"
echo "Logs in:       ${LOG_DIR}/"

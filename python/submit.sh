#!/bin/bash
# One Slurm wrapper for every script in this directory, on one shared A100 of m3166_g
# (shared GPU QOS: 1/4 node-hour per wall-hour).
#
# SCRIPT (required) selects the driver:
#   run_zakharov.py, detune_scan.py, validate_zakharov.py   -> data/raw/zakharov
#   run_espic.py, validate_espic.py                         -> data/raw/espic
# ZAK_LABELS (required by run_zakharov.py), ESP_LABELS (run_espic.py, default P1) and
# DETUNE_NDIM (detune_scan.py, default 2) are read by the drivers from the environment, which
# sbatch passes on. Give several labels as ZAK_LABELS=a,b in the environment, not through
# --export, which splits on commas.
#
# Storage: the job reads and writes in scratch (DPNL_RUN_DIR below; job I/O on home stalled
# job 62428898). When it ends -- normally, on an error, or 300 s before its time limit -- the
# run directory and the Slurm log are copied into the persistent archive data/raw/{kind}/
# and data/raw/{kind}/logs/. Finished cases are skipped and unfinished ones resume from their
# checkpoints in the run directory, so a timeout costs one resubmission.
#
# Machine settings: written for NERSC Perlmutter (one A100, shared GPU QOS, account m3166_g).
# Another account: add -A <account> to sbatch (it overrides the #SBATCH line). Job I/O goes to
# $DPNL_SCRATCH, default $SCRATCH/dark_photon_nl_plasma.
#
# Usage, from this directory (always pass -t; -J names the log):
#   mkdir -p logs                                                # once, see the -o line below
#   SCRIPT=validate_zakharov.py sbatch -t 00:30:00 -J val_zak submit.sh
#   SCRIPT=validate_espic.py sbatch -t 00:40:00 -J val_esp submit.sh
#   ZAK_LABELS=Znum SCRIPT=run_zakharov.py sbatch -t 03:00:00 -J zak_Znum submit.sh
#   DETUNE_NDIM=2 SCRIPT=detune_scan.py sbatch -t 02:00:00 -J zak_detune submit.sh
#   DETUNE_NDIM=3 SCRIPT=detune_scan.py sbatch -t 16:00:00 -J zak_det3d submit.sh
#   ESP_LABELS=P1 SCRIPT=run_espic.py sbatch -t 24:00:00 -J esp_P1 submit.sh
# Wall times on the compute A100: 2D Zakharov runs ~250 steps/s for N <= 768 (Znum: 1.8e6
# steps, ~2 h); the detuning scans took 1.2 h (2D) and 11.4 h (3D), and a scan whose points
# are all in the archive only prints its table; ES PIC ~0.14 ns per particle-step (P1: 19 h).
#SBATCH -A m3166_g
#SBATCH -C gpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH --gpus=1
#SBATCH -c 32                 # gpu_shared requires 32 cores per GPU (same 1/4-node charge)
#SBATCH -t 11:00:00
# TERM to this shell (B:) 300 s before the time limit, so that it can stop the driver and archive:
#SBATCH --signal=B:TERM@300
# Relative to the directory sbatch is called from (this one). Slurm does not create it: run
# the mkdir above once, or the job fails at once without a log.
#SBATCH -o logs/%x_%j.log

set -euo pipefail

# Slurm runs a copy of this script from its spool directory, so locate the project through
# the submission directory (python/), not through BASH_SOURCE.
SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
DPNL="$(cd "${SUBMIT_DIR}/.." && pwd)"
[[ -f "${DPNL}/python/${SCRIPT:-run_zakharov.py}" ]] || {
    echo "submit.sh must be submitted from dark_photon_nl_plasma/python" >&2; exit 2; }
RUN_ROOT="${DPNL_SCRATCH:-${SCRATCH:?no SCRATCH: set DPNL_SCRATCH}/dark_photon_nl_plasma}"

: "${SCRIPT:?set SCRIPT, e.g. SCRIPT=validate_zakharov.py sbatch -t 00:30:00 submit.sh}"
case "${SCRIPT}" in
    run_zakharov.py|detune_scan.py|validate_zakharov.py) KIND=zakharov ;;
    run_espic.py|validate_espic.py) KIND=espic ;;
    *)
        echo "unknown SCRIPT=${SCRIPT}: use run_zakharov.py, detune_scan.py," \
             "validate_zakharov.py, run_espic.py or validate_espic.py" >&2
        exit 2 ;;
esac
if [[ "${SCRIPT}" == run_zakharov.py ]]; then
    : "${ZAK_LABELS:?set ZAK_LABELS (e.g. ZAK_LABELS=Znum SCRIPT=run_zakharov.py sbatch ...)}"
fi

export DPNL_RUN_DIR="${RUN_ROOT}/${KIND}"                    # job I/O of the drivers
ARCHIVE_DIR="${DPNL}/data/raw/${KIND}"                       # persistent (link or directory)
LOG="${SUBMIT_DIR}/logs/${SLURM_JOB_NAME:-}_${SLURM_JOB_ID:-}.log"
PID=''

archive() {
    # Copy the run directory and the log into the archive. Runs on every exit; TERM is
    # ignored from here on so that the copy is not cut short.
    local status=$?
    trap '' TERM
    trap - EXIT
    set +e
    echo "archiving ${DPNL_RUN_DIR}/ -> ${ARCHIVE_DIR}/"
    mkdir -p "${ARCHIVE_DIR}/logs"
    if [[ -d "${DPNL_RUN_DIR}" ]]; then
        # *.tmp.npz are checkpoints being written (also by other jobs in this directory)
        rsync -a --exclude='*.tmp.npz' "${DPNL_RUN_DIR}/" "${ARCHIVE_DIR}/"
        echo "rsync of the run directory: exit code $?"
    fi
    echo "job ends with exit code ${status}"
    if [[ -f "${LOG}" ]]; then
        rsync -a "${LOG}" "${ARCHIVE_DIR}/logs/"
    fi
    exit "${status}"
}

on_term() {
    # Time limit (--signal) or scancel: stop the driver, then archive through the EXIT trap.
    echo "TERM received: stopping ${SCRIPT} and archiving"
    if [[ -n "${PID}" ]]; then
        kill -TERM "${PID}" 2>/dev/null || true
        wait "${PID}" 2>/dev/null || true
    fi
    exit 143
}

trap archive EXIT
trap on_term TERM

mkdir -p "${DPNL_RUN_DIR}"
cd "${DPNL}/python"
module load python/3.13-26.11.0

export OMP_NUM_THREADS=1
echo "SCRIPT = ${SCRIPT}, ZAK_LABELS = ${ZAK_LABELS:-}, ESP_LABELS = ${ESP_LABELS:-}," \
     "DETUNE_NDIM = ${DETUNE_NDIM:-}"
echo "DPNL_RUN_DIR = ${DPNL_RUN_DIR}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

# In the background, so that this shell can act on TERM while the driver runs.
python -u "${SCRIPT}" &
PID=$!
STATUS=0
wait "${PID}" || STATUS=$?
echo "${SCRIPT} exited with code ${STATUS}"
exit "${STATUS}"

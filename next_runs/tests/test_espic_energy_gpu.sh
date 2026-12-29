#!/bin/bash
# GPU part of test_espic_energy.py (RUN_PLAN.md E0): pusher identity against HEAD and the
# reduced P1 sweep (~10 min per run on an A100; HEAD repeats it if the wall time allows).
# Same machine settings as python/submit.sh (NERSC Perlmutter, one shared A100, m3166_g).
# Job I/O in scratch; on exit the outputs and the log are copied to
# data/verification/e0_energy/. Submit from next_runs/tests:
#   sbatch -o "$SCRATCH/dark_photon_nl_plasma/e0_energy/e0_energy_%j.log" test_espic_energy_gpu.sh
#SBATCH -A m3166_g
#SBATCH -C gpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH --gpus=1
#SBATCH -c 32                 # gpu_shared requires 32 cores per GPU (same 1/4-node charge)
#SBATCH -t 00:45:00
#SBATCH -J e0_energy

set -uo pipefail

TESTS="${SLURM_SUBMIT_DIR:-$(pwd)}"
DPNL="$(cd "${TESTS}/../.." && pwd)"
[[ -f "${TESTS}/test_espic_energy.py" ]] || {
    echo "submit from dark_photon_nl_plasma/next_runs/tests" >&2; exit 2; }
export E0_OUT_DIR="${SCRATCH:?no SCRATCH}/dark_photon_nl_plasma/e0_energy"
ARCHIVE="${DPNL}/data/verification/e0_energy"
LOG="${E0_OUT_DIR}/e0_energy_${SLURM_JOB_ID:-}.log"

archive() {
    local status=$?
    mkdir -p "${ARCHIVE}"
    rsync -a "${E0_OUT_DIR}/" "${ARCHIVE}/"
    echo "copied ${E0_OUT_DIR}/ -> ${ARCHIVE}/ (rsync exit code $?); job exit code ${status}"
    [[ -f "${LOG}" ]] && rsync -a "${LOG}" "${ARCHIVE}/"
    exit "${status}"
}
trap archive EXIT

mkdir -p "${E0_OUT_DIR}"
cd "${TESTS}"
module load python/3.13-26.11.0
export OMP_NUM_THREADS=1
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
python -u test_espic_energy.py --gpu

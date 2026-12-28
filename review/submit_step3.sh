#!/bin/bash
# Step 3 of review finding 1: accumulated-heat sweeps at a weaker drive and at a slower sweep,
# four runs side by side on one shared A100 of m3166_g (1/4 node-hour per wall-hour).
#   Zw3e-5  R = 3, 9      E_DP = 3e-5, A = 5.6, N = 768   (references: Zw3e-5-A6, -s1)
#   ZhA25   R = 0, 9      E_DP = 3e-4, A = 25,  N = 256   (R = 0 is its own reference)
# Job I/O goes to scratch and is copied to review/out when the job ends (normally, on an
# error, or 300 s before the time limit); the runs checkpoint, so a resubmission resumes them.
#
# Usage, from review/:   mkdir -p out && sbatch submit_step3.sh
#SBATCH -A m3166_g
#SBATCH -C gpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH --gpus=1
#SBATCH -c 32
#SBATCH -t 05:00:00
#SBATCH -J acc_step3
#SBATCH --signal=B:TERM@300
#SBATCH -o out/%x_%j.log

set -euo pipefail

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
DPNL="$(cd "${SUBMIT_DIR}/.." && pwd)"
[[ -f "${DPNL}/review/run_accumulated_shift.py" ]] || {
    echo "submit_step3.sh must be submitted from dark_photon_nl_plasma/review" >&2; exit 2; }
export ACC_OUT_DIR="${SCRATCH:?no SCRATCH}/dark_photon_nl_plasma/review"
PIDS=()

archive() {
    local status=$?
    trap '' TERM
    trap - EXIT
    set +e
    rsync -a --exclude='*.tmp.npz' "${ACC_OUT_DIR}/" "${DPNL}/review/out/"
    echo "copied ${ACC_OUT_DIR}/ to review/out (rsync exit code $?); job ends with ${status}"
    exit "${status}"
}

on_term() {
    echo "TERM received: stopping the runs"
    for pid in "${PIDS[@]}"; do
        kill -TERM "${pid}" 2>/dev/null || true
    done
    wait
    exit 143
}

trap archive EXIT
trap on_term TERM

mkdir -p "${ACC_OUT_DIR}"
cd "${DPNL}"
module load python/3.13-26.11.0
export OMP_NUM_THREADS=1
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

for cfg in "Zw3e-5 3" "Zw3e-5 9" "ZhA25 0" "ZhA25 9"; do
    set -- ${cfg}
    ACC_POINT=$1 ACC_R=$2 ACC_SEED=0 python -u review/run_accumulated_shift.py \
        > "${ACC_OUT_DIR}/acc_$1_R$2_seed0.log" 2>&1 &
    PIDS+=($!)
done

STATUS=0
for pid in "${PIDS[@]}"; do
    wait "${pid}" || STATUS=$?
done
echo "runs exited with code ${STATUS}"
exit "${STATUS}"

#!/bin/bash
# One shared A100 of m3166_g for the verification runs of review/REVIEW_2.md
# (run_gpu_case.py; same Slurm settings as python/submit.sh: 1/4 node-hour per wall-hour).
#
# CASES (required): space-separated case names of run_gpu_case.py, run one after another.
# Job I/O (checkpoints, tables, log) is in scratch; finished tables and the log are copied to
# review/round2/lead/gpu/ when the driver ends. A job that hits its time limit leaves its
# checkpoints in scratch: resubmit the same line and it resumes.
#
# Usage, from this directory:
#   mkdir -p /pscratch/sd/g/gab97/dark_photon_nl_plasma/review/round2_gpu/logs     # once
#   CASES="cont-Z2d-w1e-8" sbatch -t 01:40:00 -J r2_cont2d gpu_job.sh
#SBATCH -A m3166_g
#SBATCH -C gpu
#SBATCH -q shared
#SBATCH -N 1
#SBATCH --gpus=1
#SBATCH -c 32                 # gpu_shared requires 32 cores per GPU (same 1/4-node charge)
#SBATCH -t 02:00:00
#SBATCH -o /pscratch/sd/g/gab97/dark_photon_nl_plasma/review/round2_gpu/logs/%x_%j.log

set -euo pipefail

: "${CASES:?set CASES, e.g. CASES='rev-w3e-9' sbatch -t 02:00:00 -J r2_rev3 gpu_job.sh}"
LEAD=/global/u1/g/gab97/entity/dark_photon_nl_plasma/review/round2/lead
RESULTS="${LEAD}/gpu"
export GPU_RUN_DIR=/pscratch/sd/g/gab97/dark_photon_nl_plasma/review/round2_gpu
LOG="${GPU_RUN_DIR}/logs/${SLURM_JOB_NAME:-}_${SLURM_JOB_ID:-}.log"

module load python/3.13-26.11.0
export OMP_NUM_THREADS=1
echo "CASES = ${CASES}"
echo "GPU_RUN_DIR = ${GPU_RUN_DIR}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

STATUS=0
python -u "${LEAD}/run_gpu_case.py" ${CASES} || STATUS=$?
echo "run_gpu_case.py exited with code ${STATUS}"

# Copy the finished tables (not the checkpoints) and the log next to the scripts.
mkdir -p "${RESULTS}"
for name in ${CASES}; do
    if [[ -f "${GPU_RUN_DIR}/${name}.npz" ]]; then
        cp "${GPU_RUN_DIR}/${name}.npz" "${RESULTS}/"
    fi
done
if [[ -f "${LOG}" ]]; then
    cp "${LOG}" "${RESULTS}/"
fi
exit "${STATUS}"

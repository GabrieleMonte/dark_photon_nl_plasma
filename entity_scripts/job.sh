#!/bin/bash
#SBATCH -A m3166_g
#SBATCH -C gpu
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --gpus-per-task=1
#
# NOTE: no "-N 1". Under the regular QOS that makes the allocation EXCLUSIVE --
# a whole 4-GPU node for a job that uses one GPU, so it waits for an entirely
# free node and is charged 4x. Every QOS on this account has identical priority
# (67679; sacctmgr show qos), so there is no priority to buy -- the only lever
# is footprint. Submitting with "-q shared" and no -N lets Slurm backfill the
# job onto any node with a spare GPU.
#SBATCH --mail-type=end,fail
# (no --mail-user: Slurm mails the submitting user)
#
# Experiment 1 on NERSC Perlmutter -- one run of the T_perp scan.
# Submitted by submit.sh, which sets TAG, -J, -q, -t and the log paths.
#
# NERSC NOTES (these differ from the Lonestar6 scripts in pgens/dpdm/, which are
# left untouched on the dpdm branch):
#   -A m3166_g   GPU allocations take the _g suffix; m3166 alone is CPU-only
#                and the job will be rejected.
#   -C gpu       required to land on a GPU node at all.
#   srun         not ibrun. One task, one A100.
#   -c 32        Perlmutter GPU nodes are 64 physical cores / 4 GPUs; 32 logical
#                cores per task keeps one task on one NUMA domain.
# The binary is CUDA+Serial, so OpenMP threading is irrelevant here; the host
# thread only drives the device.

set -euo pipefail

# The compute node must see the SAME toolchain the binary was built against
# (CUDA 12.4 + gcc-native/13), not the login defaults. See nersc_env.sh.
#
# NOT $BASH_SOURCE: SLURM copies the batch script to /var/spool/slurmd, so a
# path relative to it resolves inside the spool directory and the source fails.
# submit.sh exports ENV_SH; the default is for a bare `sbatch job.sh`.
ENV_SH=${ENV_SH:-$HOME/entity/pgens/dpdm/collisions/nersc_env.sh}
[[ -f $ENV_SH ]] || { echo "no env script at $ENV_SH"; exit 1; }
source "$ENV_SH"

TAG=${TAG:?set TAG, e.g. TAG=p00}
EXE=${EXE:-$ENTITY_EXE}
ROOT=${ROOT:-$SCRATCH/dpdm/exp1/$TAG}
# submit.sh always exports CFG; this fallback is for a bare `sbatch job.sh`.
CFG=${CFG:-$HOME/entity/pgens/dpdm/collisions/exp1/${TAG}.toml}

[[ -x $EXE ]] || { echo "no executable at $EXE -- build first (see README_NERSC.md)"; exit 1; }
[[ -f $CFG ]] || { echo "no config at $CFG -- run make_exp1.py"; exit 1; }

mkdir -p "$ROOT"
cp "$CFG" "$ROOT/${TAG}.toml"
# RUNTIME overrides simulation.runtime in the COPY, never in the repo config.
# The smoke test uses this to reach the end of a run in minutes; the dumps it
# produces are the point, not the physics.
if [[ -n ${RUNTIME:-} ]]; then
  # Floats, with an explicit decimal point -- Entity's TOML reader rejects an
  # integer where the pgen expects real_t.
  rt=$(awk "BEGIN{printf \"%.1f\", ${RUNTIME}}")
  sed -i "s/^  runtime = .*/  runtime = ${rt}/" "$ROOT/${TAG}.toml"
  # Deliberately does NOT rescale interval_time. The previous version ran
  #   sed "s/^  interval_time = 10.0/.../"
  # where the unescaped "." is a regex wildcard, so it also matched the
  # CHECKPOINT line "interval_time = 1000.0" ("10" + any + "0") and produced
  # "interval_time = 2.5.0", which fails the TOML parser. A short RUNTIME
  # already yields few dumps, so no rescale is needed.
  echo "RUNTIME override: ${RUNTIME}"
fi
cd "$ROOT"

# --id=0 rather than `| head -1`. A GPU node has four devices, so nvidia-smi
# writes four lines; head closes the pipe after the first, nvidia-smi takes
# SIGPIPE, and `set -o pipefail` fails the whole job with exit 141. Whether the
# four lines land in the pipe buffer before head exits is a race, so this killed
# run p03 (job 59149473, 12 s) while p00 and p01 survived it.
echo "host=$(hostname)  gpu=$(nvidia-smi --id=0 --query-gpu=name --format=csv,noheader)"
echo "exe=$EXE"
echo "cfg=$ROOT/${TAG}.toml"
nvidia-smi --id=0 --query-gpu=memory.total --format=csv,noheader

# Added in dark_photon_nl_plasma/entity_scripts: copy the run directory to the persistent
# archive when the job ends, also on failure (ARCHIVE is exported by submit.sh; unset = no
# copy, as in the original). A job killed at its time limit may be cut short: rerun the rsync.
trap '[[ -n ${ARCHIVE:-} ]] && rsync -a "$ROOT/" "$ARCHIVE/$TAG/"' EXIT

# RESUME=1 restarts from the latest checkpoint in $ROOT/$TAG (off by default, so every
# earlier submission behaves as before).
srun -n 1 --gpus-per-task=1 "$EXE" -input "$ROOT/${TAG}.toml" ${RESUME:+-resume}

echo "done: $(date)"

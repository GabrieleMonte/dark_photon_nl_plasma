#!/bin/bash
# 2D PIC overlap test on Perlmutter (decks from make_overlap.py).
#
#   ./submit.sh g0              # gate: ~1 h, speed + noise floor + grid heating
#   WALL=30:00:00 ./submit.sh s1     # shared QOS allows up to 48 h
#   RESUME=1 WALL=12:00:00 ./submit.sh s1   # continue from the last checkpoint
#
# Uses ./job.sh (one task, one A100, -A m3166_g, srun) under the shared QOS, so each job is
# charged 1/4 node-hour per wall-hour. The run writes to $SCRATCH/dpdm/overlap/<tag>; job.sh
# copies that directory to the persistent archive (../data/raw/entity_overlap) when it ends.
#
# Cost (2026-12-05 estimate, ~3 ns per particle-step, x2 once the plasma is turbulent;
# 280^2 cells x 64 ppc x 2 species = 1.0e7 particles, dt = 0.01406/omega_p):
#   g0   1.07e5 steps   ~1 h     ~0.25 node-hours
#   s0   3.66e5 steps   ~5 h     ~1.3
#   s1   1.46e6 steps   ~20 h    ~5.1   (one job; checkpoints every 1000/omega_p)
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
JOB="$HERE/job.sh"
ARCHIVE="$HERE/../data/raw/entity_overlap"
TAGS=${*:?usage: ./submit.sh g0 [s0 s1]}
WALL=${WALL:-01:30:00}

mkdir -p "$SCRATCH/dpdm/overlap/logs"
for tag in $TAGS; do
  [[ -f $HERE/$tag.toml ]] || { echo "skip $tag: no deck (run make_overlap.py)"; continue; }
  jid=$(sbatch --parsable \
      -J "ov_${tag}" -q shared -t "$WALL" \
      -o "$SCRATCH/dpdm/overlap/logs/${tag}.o%j" \
      -e "$SCRATCH/dpdm/overlap/logs/${tag}.e%j" \
      --export=ALL,TAG="$tag",CFG="$HERE/$tag.toml",RUNTIME="",RESUME="${RESUME:-}",\
ENV_SH="$HERE/nersc_env.sh",ROOT="$SCRATCH/dpdm/overlap/${tag}",ARCHIVE="$ARCHIVE" \
      "$JOB")
  echo "submitted $tag -> job $jid  (shared, $WALL)"
done

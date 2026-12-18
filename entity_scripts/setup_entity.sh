#!/bin/bash
# Build Entity with the DPDM problem generator on NERSC Perlmutter (one A100, CUDA).
#
#   ./setup_entity.sh            # clone, check out, install the pgen, configure, build (~30 min)
#
# What it does:
#   1. Clone upstream Entity into $ENTITY_SRC (default $HOME/entity-dpdm) and check out
#      ENTITY_COMMIT, the upstream commit our fork branches from. The fork changes no file
#      under src/, cmake/ or extern/; it only adds the problem generator, so upstream at this
#      commit plus the two headers below rebuilds the code we ran.
#   2. Copy pgen.hpp and coulomb.hpp from this directory into $ENTITY_SRC/pgens/dpdm/.
#   3. Source nersc_env.sh (pinned toolchain: CUDA 12.4, GCC 13, CMake 3.30; it sets
#      ENTITY_BUILD, default $SCRATCH/entity-build/dpdm-cuda, and ENTITY_EXE) and build.
#   4. Check that Kokkos was configured with the CUDA backend.
#
# Settings (environment): ENTITY_SRC, ENTITY_BUILD, ENTITY_REPO, ENTITY_COMMIT, JOBS.
# The build flags are those of all our runs and must not change: deposit = esirkepov,
# shape_order = 5, precision = double (the measurement is an energy budget at the 1e-6 level).
# Pitfalls met on Perlmutter, and why each setting is needed, are in README.md here.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ENTITY_REPO=${ENTITY_REPO:-https://github.com/entity-toolkit/entity.git}
ENTITY_COMMIT=${ENTITY_COMMIT:-7f608f690c542c45bbbe50f1e77732a075193200}
export ENTITY_SRC=${ENTITY_SRC:-$HOME/entity-dpdm}
JOBS=${JOBS:-16}

# --- 1. Source tree at the pinned upstream commit ---
if [[ ! -d "$ENTITY_SRC/.git" ]]; then
    git clone "$ENTITY_REPO" "$ENTITY_SRC"
fi
cd "$ENTITY_SRC"
git fetch -q origin
git checkout -q "$ENTITY_COMMIT"
# Only for extern/Kokkos/bin/nvcc_wrapper; Kokkos and ADIOS2 themselves are fetched by CMake.
git submodule update --init extern/Kokkos
echo "Entity at $(git log -1 --format='%h %ci %s')"

# --- 2. Problem generator ---
mkdir -p pgens/dpdm
cp "$HERE/pgen.hpp" "$HERE/coulomb.hpp" pgens/dpdm/
echo "installed pgens/dpdm/{pgen.hpp,coulomb.hpp} from $HERE"

# --- 3. Configure and build ---
set +u                        # module scripts reference unset variables
source "$HERE/nersc_env.sh"
set -u
mkdir -p "$(dirname "$ENTITY_BUILD")"
cmake -S . -B "$ENTITY_BUILD" \
    -D CMAKE_CXX_COMPILER="$PWD/extern/Kokkos/bin/nvcc_wrapper" \
    -D CMAKE_C_COMPILER=/opt/cray/pe/gcc-native/13/bin/gcc \
    -D pgen=dpdm -D deposit=esirkepov -D shape_order=5 -D precision=double \
    -D Kokkos_ENABLE_CUDA=ON -D Kokkos_ARCH_AMPERE80=ON -D Kokkos_ENABLE_SERIAL=ON \
    -D CMAKE_IGNORE_PATH="$PWD/cmake" | tee "$ENTITY_BUILD.configure.log"
cmake --build "$ENTITY_BUILD" -j "$JOBS"

# --- 4. Backend check: a Serial-only build runs ~100x slower and looks the same ---
if ! grep -q "CUDA" <(grep -i "Kokkos.*backend" "$ENTITY_BUILD.configure.log"); then
    echo "WARNING: configure log does not list a CUDA Kokkos backend; see README.md" >&2
fi
[[ -x "$ENTITY_EXE" ]] || { echo "no executable at $ENTITY_EXE" >&2; exit 1; }
echo "built $ENTITY_EXE"

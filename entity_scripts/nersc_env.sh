# Source this before configuring, building, or running on Perlmutter.
#   source pgens/dpdm/collisions/nersc_env.sh
#
# WHY THESE VERSIONS, not the login defaults (cudatoolkit/13.2, gcc-native/14):
#   nvcc 13.2 has a deterministic internal compiler error on this source --
#     nvcc error : '"$CICC_PATH/cicc"' died due to signal 11
#   building src/output/writer.cpp. It reproduces every time, at -j16 and -j4,
#   with 240 GB free, so it is an ICE and not a resource problem. CUDA 12.4
#   compiles it.
#   GCC 13.2 then follows from CUDA 12.4's host-compiler support window, and it
#   happens to match the Lonestar6 build (DPDM_PIC_NOTES.md:472, "the binary
#   needs GCC 13's libstdc++"), so the two machines now agree.
module load cmake/3.30.2
module swap cudatoolkit/13.2 cudatoolkit/12.4 2>/dev/null || module load cudatoolkit/12.4
module swap gcc-native/14 gcc-native/13     2>/dev/null || module load gcc-native/13

export NVCC_WRAPPER_DEFAULT_COMPILER=/opt/cray/pe/gcc-native/13/bin/g++
export ENTITY_SRC=${ENTITY_SRC:-$HOME/entity}
export ENTITY_BUILD=${ENTITY_BUILD:-$SCRATCH/entity-build/dpdm-cuda}
export ENTITY_EXE=$ENTITY_BUILD/src/entity.xc

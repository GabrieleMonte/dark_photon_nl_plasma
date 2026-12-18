# entity_scripts

Inputs and scripts for the 2D electromagnetic PIC "overlap test" with Entity: sweep a
dark-photon drive through resonance in a kinetic plasma and compare the deposit with the driven
Zakharov model.

## Status

| Run | What | Status |
|---|---|---|
| `g0` | Gate: speed, noise floor and numerical heating of the setup (first 7% of `s1`) | **Ran and passed** (job 62723939, 0.9 h, 0.23 node-hours) |
| `s0` | Sweep at `A = 2` (machinery check) | **Held, never run** |
| `s1` | Sweep at `A = 4` (the test) | **Held, never run** |

**Why the production runs were held.** The test was designed at `E_DP = 3e-3`, the weakest
drive an explicit EM PIC could afford. The 2D Zakharov twins of these sweeps (`Zo-A2`, `Zo-A4`
in `../data/manifest.csv`) showed that at this drive the collapse starts only *after* the
crossing: the pump stores more than the full linear deposit (`max W0/Q_lin = 1.35–1.43`) and
gives `f = 0.97–1.21`. That is a different regime from the weak, slow sweeps that set bounds
(`../notebooks/04_regime_condition.ipynb`). The kinetic check was done instead with the
electrostatic PIC in `../python/espic.py`, at `E_DP = 1e-4` (`../notebooks/05_robustness.ipynb`).
An EM PIC run in the right regime (`E_DP = 3e-4`) was estimated at ~100 node-hours.

**What the gate measured** (`python judge_g0.py`, reading `../data/entity_g0/`):

- numerical heating `1.5e-6 W* ω_p`, i.e. 0.5% of `Q_lin` over `s1` (limit 5%);
- late field noise `6.0e-3 W*` (limit 0.01);
- drive amplitude equal to the deck value `A0 = 9.4868e-5`;
- 30.7 ms per step, so `s0` ~6 h and `s1` ~25 h on one A100.

## Files

| File | Role |
|---|---|
| `setup_entity.sh` | Clones Entity at the pinned commit, installs the problem generator, builds (Perlmutter). |
| `make_overlap.py` | Generates the three decks from the drive, the Zakharov linewidth and `A`. |
| `g0.toml`, `s0.toml`, `s1.toml` | Entity decks (generated; do not hand-edit). |
| `judge_g0.py` | Gate analysis: heating, noise, drive amplitude, cost projection. |
| `submit.sh` | Submits one job per tag through `job.sh`. |
| `job.sh` | Slurm job: one task, one A100, shared queue. |
| `nersc_env.sh` | Toolchain the Entity binary must be built and run with. |
| `pgen.hpp`, `coulomb.hpp` | The DPDM problem generator the decks use (`setup.drive = "landau_zener"`, quiet loading), and its collision header. |

`pgen.hpp`, `coulomb.hpp`, `job.sh` and `nersc_env.sh` are **copies** of tracked files, because
Entity builds from `pgens/dpdm/`. Source commits: `pgens/dpdm/pgen.hpp` 521d75ab,
`pgens/dpdm/coulomb.hpp` 4bde9309, `pgens/dpdm/collisions/nersc_env.sh` cd71c9bc,
`pgens/dpdm/collisions/exp1/job.sh` 4bde9309 plus the uncommitted `RESUME` option. The copy of
`job.sh` adds one `trap` line that archives the run directory when the job ends, and drops the
`--mail-user` line so that Slurm mails whoever submits.

## Build Entity and run

**What you need.** Entity is the GPU particle-in-cell code of the Entity toolkit
(https://github.com/entity-toolkit/entity). Our runs used upstream commit `7f608f69` (merge of
PR #211, 2026-07-27) with one addition: the problem generator `pgens/dpdm/`, whose two headers
`pgen.hpp` and `coulomb.hpp` are in this directory. Our fork changes nothing under `src/`,
`cmake/` or `extern/`, so upstream at that commit plus these two files rebuilds the same code.

**On NERSC Perlmutter**, one command does it all (clone, check out, install the problem
generator, configure, build; about 30 min):

```sh
cd entity_scripts
./setup_entity.sh                   # ENTITY_SRC (default $HOME/entity-dpdm), ENTITY_BUILD,
                                    # JOBS can be set in the environment
```

Then run, from this directory:

```sh
./submit.sh g0                              # gate, ~1 h
WALL=30:00:00 ./submit.sh s1                # shared queue allows up to 48 h
RESUME=1 WALL=12:00:00 ./submit.sh s1       # continue from the last checkpoint
```

`job.sh` charges account `m3166_g`; with another account, edit its `#SBATCH -A` line. A run
writes to `$SCRATCH/dpdm/overlap/<tag>`, and `job.sh` copies that directory to
`../data/raw/entity_overlap/<tag>` when the job ends. To make new decks (another drive or
adiabaticity), edit the configuration block of `make_overlap.py` and run it.

**Build settings, and why** (each was needed on Perlmutter; see `nersc_env.sh`):

- **Toolchain pinned to CUDA 12.4 and GCC 13**, not the login defaults (CUDA 13.2, GCC 14).
  `nvcc` 13.2 dies with an internal compiler error on `src/output/writer.cpp`, at 93% of the
  build.
- **`CMAKE_CXX_COMPILER` set to Kokkos's `nvcc_wrapper`** (hence the `extern/Kokkos`
  submodule), with `NVCC_WRAPPER_DEFAULT_COMPILER` naming GCC 13. Otherwise CMake picks the
  system GCC, which has no C++20.
- **Dependencies fetched by CMake** (Kokkos 5.0.1, ADIOS2 v2.11.0, as pinned in Entity's
  `cmake/dependencies.cmake`). Do not build from the submodules with
  `FETCHCONTENT_FULLY_DISCONNECTED=ON`: out-of-tree builds then fail.
- **`CMAKE_IGNORE_PATH=$PWD/cmake`**: otherwise `find_package(adios2)` picks up the repository's
  own `cmake/adios2Config.cmake` and the link fails late.
- **Check the CUDA backend.** The configure output must list Kokkos backends `SERIAL;CUDA`; a
  Serial-only build runs but is ~100× slower. `setup_entity.sh` checks this.
- **Physics flags fixed:** `deposit=esirkepov`, `shape_order=5`, `precision=double`.
- **Build in `$SCRATCH`** (several GB); scratch is purged after ~8 weeks, and the build is
  reproducible from the script.

**Elsewhere:** the same recipe applies with that machine's CUDA and GCC versions,
`Kokkos_ARCH_*` for its GPU, and its batch system in place of `job.sh`.

Units: `skindepth0 = 1` and `densities = [2.0]` give `ω_pe = 1`; lengths in `c/ω_p`,
temperatures in `m_e c²`, drive amplitude `A0 = v_q/c = E_DP T_e^{1/2}`.

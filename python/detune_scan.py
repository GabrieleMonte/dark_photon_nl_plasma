"""
Adiabatic (A -> infinity) limit of the swept deposit from fixed-detuning steady states (F1 in
DPDM_SWEPT_RESONANCE.md).

For a sweep slow enough that the plasma tracks its steady state at each detuning Delta,
    f_inf = Q_in/Q_lin = int P_ss(Delta) dDelta / (pi E_DP^2/2),
which is 1 for a linear oscillator of any width. The sweep's history matters: before the
crossing the plasma is quiet, after it the turbulence made at resonance is carried along. So
each detuning is run from two states:
  hot   restart from a turbulent on-resonance state (T_SPIN at Delta = 0), drive phase kept
        continuous (clock reset to 0 at the branch);
  cold  fresh plasma with seed noise, as the approach side sees it.

Workflow:
  1. Spin up the hot state (fixed resonance to T_SPIN), checkpointed.
  2. For every Delta in DELTA_OVER_ZETA*ZETA_REF and both branches, run T_RUN and average P_in
     over the late half; results are saved after each run, so the scan resumes.
  3. Integrate the profiles: hot, cold, and sweep-like (cold for Delta < 0, hot for Delta >= 0),
     with a Delta^-2 tail beyond the last point.

Units: x [lambda_De], t [1/omega_p], Delta and zeta [omega_p], energies [W_*], P [omega_p W_*].

Directories: RUN_DIR is where a job writes (submit.sh points it to scratch through
DPNL_RUN_DIR and copies it into ARCHIVE_DIR when the job ends); ARCHIVE_DIR = data/raw/zakharov
is the persistent archive and the default RUN_DIR. Inputs (the hot state, the points already
done, and in 3D the table and final checkpoint of Z3long) are read from RUN_DIR when they are
there, else from ARCHIVE_DIR, so a scan that is complete in the archive only prints its table.

Output: RUN_DIR/detune_{tag}.npz (per-run means, errors and coarse P_in series) and a table
on stdout; in 2D also the hot state RUN_DIR/detune_{tag}_hot.ckpt.npz.
"""

import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from zakharov import DrivenZakharov, me_over_mp, Gamma_c_RN, k_c_RN, nu_s_def, savez_atomic


# ---- configuration --------------------------------------------------
# DETUNE_NDIM=2 (default) is the original 2D scan, unchanged. DETUNE_NDIM=3 is the 3D plateau
# scan: its hot state is the final checkpoint of the long 3D fixed run (Z3long, t = 3e5), its
# |zeta| is measured from that run's late half, and each branch runs only where the sweep uses
# it (cold before the crossing, hot after), on a grid finer in the core.
NDIM = int(os.environ.get('DETUNE_NDIM', '2'))
N, L, E_DP = 256, 512.0, 1e-4                # dx = 2 lambda_De in both dimensions
Ws0 = 1e-12
T_RUN = 3e4                                  # per detuning and branch [1/omega_p]
DIAG_EVERY = 10                              # steps
N_BLOCKS = 6                                 # blocks for the late-half error and the trend
BRANCHES = ('hot', 'cold')
ARCHIVE_DIR = HERE.parent / 'data' / 'raw' / 'zakharov'       # persistent archive
RUN_DIR = Path(os.environ.get('DPNL_RUN_DIR') or ARCHIVE_DIR)  # job I/O

if NDIM == 2:
    DT, SEED = 1.0, 0                        # [1/omega_p], as Zp
    ZETA_REF = 6.9e-4                        # 2D |zeta| at 1e-4 over t = 1.5-3e4 [omega_p]
    DELTA_OVER_ZETA = (-6, -4, -3, -2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2, 3, 4, 6, 8)
    GRID = {branch: DELTA_OVER_ZETA for branch in BRANCHES}
    T_SPIN = 3e4                             # hot-state spin-up at resonance [1/omega_p]
elif NDIM == 3:
    DT, SEED = 2.0, 1                        # as Z3long
    GRID = {'cold': (-3, -2, -1.5, -1, -0.75, -0.5, -0.25),
            'hot': (0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4)}
    T_SPIN = None                            # hot state comes from Z3long
    # Z3long (run_zakharov.py): its table and final checkpoint, from RUN_DIR when the
    # finished run is there, else from the archive.
    SOURCE_TAG = f'zak3d_Edp{E_DP:.0e}_N{N}_L{L:.0f}_nus{nu_s_def:g}_wdot0e+00_seed1_v0'
    SOURCE_DIR = RUN_DIR if (RUN_DIR / f'{SOURCE_TAG}.dat').exists() else ARCHIVE_DIR
    SOURCE = SOURCE_DIR / SOURCE_TAG
else:
    raise ValueError(f'DETUNE_NDIM must be 2 or 3, got {NDIM}')

TAG = f'zak{NDIM}d_Edp{E_DP:.0e}_N{N}_L{L:.0f}_nus{nu_s_def:g}_seed{SEED}'
OUT_NPZ = RUN_DIR / f'detune_{TAG}.npz'


def in_run_or_archive(name):
    """RUN_DIR/name, or ARCHIVE_DIR/name when the file exists only in the archive."""
    if not (RUN_DIR / name).exists() and (ARCHIVE_DIR / name).exists():
        return ARCHIVE_DIR / name
    return RUN_DIR / name


# The 2D hot state is spun up into RUN_DIR when it is in neither directory.
if NDIM == 2:
    HOT_CKPT = in_run_or_archive(f'detune_{TAG}_hot.ckpt.npz')
else:
    HOT_CKPT = Path(f'{SOURCE}.ckpt.npz')
RESULTS_IN = in_run_or_archive(OUT_NPZ.name)      # points already done


def zeta_from_fixed_run(dat_path, T_end=3e5):
    """|zeta| = E_DP/(2 sqrt<W0>) [omega_p] over the late half of a finished fixed run."""
    if not dat_path.exists():
        raise FileNotFoundError(f'{dat_path} missing: run Z3long (run_zakharov.py) first')
    table = np.loadtxt(dat_path)
    t, W0 = table[:, 0], table[:, 1]
    if t[-1] < 0.999*T_end:
        raise RuntimeError(f'{dat_path.name} ends at t = {t[-1]:.3g} < {T_end:.0e}')
    W0_late = W0[t >= 0.5*t[-1]].mean()
    if not (np.isfinite(W0_late) and W0_late > 0):
        raise FloatingPointError(f'bad late <W0> = {W0_late} in {dat_path.name}')
    return E_DP/(2*np.sqrt(W0_late))


if NDIM == 3:
    ZETA_REF = zeta_from_fixed_run(Path(f'{SOURCE}.dat'))
    print(f'3D |zeta| from Z3long late half: {ZETA_REF:.3e} omega_p', flush=True)


# ---- helpers --------------------------------------------------------
def new_model(Delta0):
    """Solver with the run_zakharov.py default physics at fixed detuning Delta0."""
    return DrivenZakharov(NDIM, N, L, E_DP, mu=me_over_mp, Ti_over_Te=1.0, Gamma_c=Gamma_c_RN,
                          k_c=k_c_RN, nu_s=nu_s_def, Delta0=Delta0, wdot=0.0, t_cross=0.0,
                          use_gpu=True)


def late_stats(out):
    """Late-half mean P_in, its block error, the late/early block trend, <W0> and max nu_rms."""
    t, P = np.asarray(out['t']), np.asarray(out['P_in'])
    late = t >= 0.5*t[-1]
    blocks = np.array_split(P[late], N_BLOCKS)
    means = np.array([b.mean() for b in blocks])
    return {'P': P[late].mean(), 'P_err': means.std(ddof=1)/np.sqrt(N_BLOCKS),
            'trend': means[-1]/means[0] if means[0] != 0 else np.nan,
            'W0': np.asarray(out['W0'])[late].mean(), 'nu_max': np.max(out['nu_rms'])}


def integrate(Deltas, P):
    """int P dDelta [omega_p^2 W_*] by trapezoid plus Delta^-2 tails beyond both ends."""
    core = np.trapezoid(P, Deltas)
    tails = P[0]*abs(Deltas[0]) + P[-1]*abs(Deltas[-1])
    return core + tails, tails


def load_results():
    """Finished runs as {(branch, Delta_over_zeta): stats}, from RESULTS_IN."""
    if not RESULTS_IN.exists():
        return {}
    data = np.load(RESULTS_IN, allow_pickle=True)
    return dict(data['results'].item())


# ---- 1. hot state ---------------------------------------------------
RUN_DIR.mkdir(parents=True, exist_ok=True)
if NDIM == 3 and not HOT_CKPT.exists():
    raise FileNotFoundError(f'{HOT_CKPT} missing: the 3D hot state is Z3long\'s final checkpoint')
if not HOT_CKPT.exists():
    model = new_model(0.0)
    model.seed_noise(Ws0, seed=SEED)
    model.run(T_SPIN, DT, diag_every=DIAG_EVERY, progress_every=10000)
    model.save_state(HOT_CKPT)
    print(f'hot state saved at t = {model.t:.0f}/omega_p', flush=True)

# ---- 2. scan --------------------------------------------------------
results = load_results()
for branch in BRANCHES:
    for x in GRID[branch]:
        if (branch, x) in results:
            continue
        model = new_model(x*ZETA_REF)
        if branch == 'hot':
            model.load_state(HOT_CKPT)
            model.t = 0.0                        # phase(0) = 0: continuous with Delta = 0
        else:
            model.seed_noise(Ws0, seed=SEED)
        try:
            out = model.run(T_RUN, DT, diag_every=DIAG_EVERY)
        except FloatingPointError as exc:        # keep the scan going; the gap shows in the table
            print(f'  [FAIL] {branch} Delta = {x:+g} zeta: {exc}', flush=True)
            continue
        stats = late_stats(out)
        stats['series_t'] = np.asarray(out['t'])[::50]
        stats['series_P'] = np.asarray(out['P_in'])[::50]
        results[(branch, x)] = stats
        savez_atomic(OUT_NPZ, results=np.array(results, dtype=object), zeta_ref=ZETA_REF)
        print(f'  {branch:4s} Delta = {x:+5.1f} zeta: P = {stats["P"]:.3e} '
              f'+- {stats["P_err"]:.1e}, trend {stats["trend"]:.2f}, W0 = {stats["W0"]:.2e}, '
              f'max nu = {stats["nu_max"]:.3f}', flush=True)

# ---- 3. integrals ---------------------------------------------------
norm = np.pi*E_DP**2/2                         # int P dDelta of a linear oscillator
print(f'\n{"Delta/zeta":>10s} {"P_hot":>10s} {"P_cold":>10s}   [omega_p W_*; '
      f'linear peak E^2/(2 zeta) = {E_DP**2/(2*ZETA_REF):.2e}]')
for x in sorted(set(GRID['hot']) | set(GRID['cold'])):
    row = [results.get((b, x), {}).get('P', np.nan) for b in BRANCHES]
    print(f'{x:10.2f} {row[0]:10.3e} {row[1]:10.3e}')

# Each branch on its own grid; sweep-like = cold for Delta < 0, hot for Delta >= 0. The core
# (trapezoid) integral is the result; the Delta^-2 tails are reported but are noise-dominated.
points = {b: [(b, x) for x in GRID[b]] for b in BRANCHES}
points['sweep-like'] = ([('cold', x) for x in GRID['cold'] if x < 0]
                        + [('hot', x) for x in GRID['hot'] if x >= 0])
for name, keys in points.items():
    xs = np.array([x for _, x in keys], dtype=float)
    P = np.array([results.get(key, {}).get('P', np.nan) for key in keys])
    if np.any(~np.isfinite(P)):
        print(f'f_inf ({name}): incomplete profile', flush=True)
        continue
    total, tails = integrate(xs*ZETA_REF, P)
    print(f'f_inf ({name:10s}) = {total/norm:.3f}   (core {(total - tails)/norm:.3f}, '
          f'tails {tails/norm:.3f})', flush=True)

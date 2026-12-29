"""
Long fixed-detuning runs: do the states of the 2D detuning scan persist beyond its 3e4/omega_p?

The slow-sweep limit f_inf (python/detune_scan.py) integrates the late-half mean power of runs
of T_RUN = 3e4/omega_p per detuning, while a cosmological sweep spends ~1e9/omega_p inside
the line. This script repeats single scan points for T_LONG, ten times longer, from the same
two states:
  hot   the scan's turbulent on-resonance state (its checkpoint in data/raw/zakharov),
  cold  quiet plasma with the scan's seed noise.

Configuration through the environment (one run per process):
  LONG_BRANCH   'hot' or 'cold'
  LONG_X        detuning Delta/zeta_ref
  LONG_T        run length [1/omega_p] (default 3e5)
  LONG_NDIM     2 (default: the 2D runs, unchanged) or 3. 3D uses the 3D scan's settings
                (N = 256, L = 512, dt = 2, seed 1, zeta_ref = 4.64e-4) and its hot state, the
                final checkpoint of Z3long (run_zakharov.py), looked up in data/raw/zakharov/
                and then in next_runs/checkpoints/.

Units: x [lambda_De], t [1/omega_p], Delta and zeta [omega_p], energies [W_*], P [omega_p W_*].
Output: review/out/long_{branch}_x{x:+.2f}.npz (2D) or long3d_{branch}_x{x:+.2f}.npz (3D) with
the diagnostic series (every 10 steps) and the means of P_in over blocks of T_BLOCK.
"""

import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

from zakharov import DrivenZakharov, me_over_mp, Gamma_c_RN, k_c_RN, nu_s_def


# ---- configuration --------------------------------------------------
BRANCH = os.environ.get('LONG_BRANCH', 'hot')
X = float(os.environ.get('LONG_X', '1.0'))
T_LONG = float(os.environ.get('LONG_T', '3e5'))          # [1/omega_p]
NDIM = int(os.environ.get('LONG_NDIM', '2'))
N, L, E_DP = 256, 512.0, 1e-4                            # the scan grid (dx = 2)
T_BLOCK = 1.5e4                                          # the scan's averaging window
Ws0 = 1e-12                                              # seed noise [W_*], as the scans
if NDIM == 2:
    ZETA_REF = 6.9e-4                                    # scan reference |zeta| [omega_p]
    DT, SEED = 1.0, 0                                    # as the 2D scan
    HOT_CKPT = (ROOT / 'data' / 'raw' / 'zakharov' / f'detune_zak2d_Edp{E_DP:.0e}_N{N}_L{L:.0f}'
                f'_nus{nu_s_def:g}_seed{SEED}_hot.ckpt.npz')
elif NDIM == 3:
    ZETA_REF = 4.64e-4                                   # 3D |zeta|, Z3long late half [omega_p]
    DT, SEED = 2.0, 1                                    # as the 3D scan and Z3long
    Z3LONG_CKPT = f'zak3d_Edp{E_DP:.0e}_N{N}_L{L:.0f}_nus{nu_s_def:g}_wdot0e+00_seed1_v0.ckpt.npz'
    HOT_CKPT = next((path for path in (ROOT / 'data' / 'raw' / 'zakharov' / Z3LONG_CKPT,
                                       ROOT / 'next_runs' / 'checkpoints' / Z3LONG_CKPT)
                     if path.exists()), ROOT / 'data' / 'raw' / 'zakharov' / Z3LONG_CKPT)
else:
    raise ValueError(f'LONG_NDIM must be 2 or 3; got {NDIM}')
DIM_TAG = '' if NDIM == 2 else f'{NDIM}d'                 # 2D file names unchanged
OUT = ROOT / 'review' / 'out' / f'long{DIM_TAG}_{BRANCH}_x{X:+.2f}.npz'

if BRANCH not in ('hot', 'cold'):
    raise ValueError(f'LONG_BRANCH must be \'hot\' or \'cold\'; got {BRANCH!r}')

# ---- run --------------------------------------------------------------
model = DrivenZakharov(NDIM, N, L, E_DP, mu=me_over_mp, Ti_over_Te=1.0, Gamma_c=Gamma_c_RN,
                       k_c=k_c_RN, nu_s=nu_s_def, Delta0=X*ZETA_REF, wdot=0.0, t_cross=0.0,
                       use_gpu=True)
if BRANCH == 'hot':
    if not HOT_CKPT.exists():
        raise FileNotFoundError(f'{HOT_CKPT} missing: the scan\'s hot state (3D: also looked '
                                f'for in next_runs/checkpoints/)')
    model.load_state(HOT_CKPT)
    model.t = 0.0                                        # as detune_scan.py (2D and 3D)
else:
    model.seed_noise(Ws0, seed=SEED)

out = model.run(T_LONG, DT, diag_every=10, progress_every=50000)

# ---- block means -------------------------------------------------------
n_blocks = int(round(T_LONG/T_BLOCK))
edges = np.linspace(0, T_LONG, n_blocks + 1)
P_blocks = np.array([out['P_in'][(out['t'] > lo) & (out['t'] <= hi)].mean()
                     for lo, hi in zip(edges[:-1], edges[1:])])
OUT.parent.mkdir(parents=True, exist_ok=True)
np.savez(OUT, branch=BRANCH, x=X, zeta_ref=ZETA_REF, E_DP=E_DP, block_edges=edges,
         P_blocks=P_blocks, **{key: out[key] for key in ('t', 'W0', 'Ws', 'P_in', 'nu_rms')})
print(f'{BRANCH} x = {X:+.2f}: block means of P_in [1e-6 omega_p W_*]: '
      + ' '.join(f'{1e6*P:.2f}' for P in P_blocks), flush=True)
print(f'Wrote {OUT}', flush=True)

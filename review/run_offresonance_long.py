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

Units: x [lambda_De], t [1/omega_p], Delta and zeta [omega_p], energies [W_*], P [omega_p W_*].
Output: review/out/long_{branch}_x{x:+.2f}.npz with the diagnostic series (every 10 steps)
and the means of P_in over blocks of T_BLOCK.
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
N, L, E_DP = 256, 512.0, 1e-4                            # the scan grid (dx = 2)
ZETA_REF = 6.9e-4                                        # scan reference |zeta| [omega_p]
DT, SEED, Ws0 = 1.0, 0, 1e-12                            # as the 2D scan
T_BLOCK = 1.5e4                                          # the scan's averaging window
HOT_CKPT = (ROOT / 'data' / 'raw' / 'zakharov'
            / f'detune_zak2d_Edp{E_DP:.0e}_N{N}_L{L:.0f}_nus{nu_s_def:g}_seed{SEED}_hot.ckpt.npz')
OUT = ROOT / 'review' / 'out' / f'long_{BRANCH}_x{X:+.2f}.npz'

if BRANCH not in ('hot', 'cold'):
    raise ValueError(f'LONG_BRANCH must be \'hot\' or \'cold\'; got {BRANCH!r}')

# ---- run --------------------------------------------------------------
model = DrivenZakharov(2, N, L, E_DP, mu=me_over_mp, Ti_over_Te=1.0, Gamma_c=Gamma_c_RN,
                       k_c=k_c_RN, nu_s=nu_s_def, Delta0=X*ZETA_REF, wdot=0.0, t_cross=0.0,
                       use_gpu=True)
if BRANCH == 'hot':
    if not HOT_CKPT.exists():
        raise FileNotFoundError(f'{HOT_CKPT} missing: the scan\'s hot state')
    model.load_state(HOT_CKPT)
    model.t = 0.0                                        # as detune_scan.py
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

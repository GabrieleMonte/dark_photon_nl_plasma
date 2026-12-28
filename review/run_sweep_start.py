"""
Does the start of the sweep decide where the plasma ignites, and with it the deposit?

The stored sweeps fall into two groups (check_ignition_threshold.py): those that ignite late,
at -0.2 to -0.3 of the linear threshold Delta_th = (E_DP/8)^(2/3), deposit f = 0.63-0.72; those
that ignite early, at -0.5 to -0.8, deposit f = 0.54-0.58. The two weakest drives (Zw3e-6-A6,
Zw1e-6-A6) are in the second group although their nominal adiabaticity is that of the first.
Their window starts abruptly at -1.5 Delta_th, where the others start at -3.7 or further.

This script repeats the Zp sweep (E_DP = 1e-4, wdot = 1e-8, N = 256, L = 512) with the start
moved to SW_START and with the seed noise at SW_WS0, to see whether either moves the ignition
and the deposit.

Configuration through the environment (one run per process):
  SW_START  detuning at t = 0, Delta/Delta_th, negative (default -3.713, the Zp window)
  SW_WS0    seed sideband energy [W_*] (default 1e-12, as every stored run)
  SW_SEED   seed of the noise (default 0)

Units: x [lambda_De], t [1/omega_p], Delta [omega_p], energies [W_*], P [omega_p W_*].
Output: review/out/sweep_start{start:+.2f}_Ws{Ws0:.0e}_seed{seed}.npz with the diagnostic
series (every 10 steps) and E_DP, wdot, t_cross, Delta_th, Q_lin, Ws0, seed.
"""

import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

from zakharov import DrivenZakharov, me_over_mp, Gamma_c_RN, k_c_RN, nu_s_def


# ---- configuration --------------------------------------------------
N, L, E_DP, WDOT, DT = 256, 512.0, 1e-4, 1e-8, 1.0       # the Zp sweep
DELTA_END = 2e-3                                         # end of the window [omega_p], as Zp
DELTA_TH = (E_DP/8)**(2/3)                               # linear ignition threshold [omega_p]
X_START = float(os.environ.get('SW_START', f'{-2e-3/DELTA_TH:.3f}'))   # [Delta_th]
Ws0 = float(os.environ.get('SW_WS0', '1e-12'))           # [W_*]
SEED = int(os.environ.get('SW_SEED', '0'))
DIAG_EVERY = 10                                          # steps

if not (np.isfinite(X_START) and X_START < 0):
    raise ValueError(f'SW_START must be negative [Delta_th]; got {X_START}')
if not (np.isfinite(Ws0) and Ws0 > 0):
    raise ValueError(f'SW_WS0 must be positive [W_*]; got {Ws0}')

T_CROSS = -X_START*DELTA_TH/WDOT                         # [1/omega_p]
T_END = T_CROSS + DELTA_END/WDOT                         # [1/omega_p]
Q_LIN = np.pi*E_DP**2/(2*WDOT)                           # [W_*]
OUT = ROOT / 'review' / 'out' / f'sweep_start{X_START:+.2f}_Ws{Ws0:.0e}_seed{SEED}.npz'


# ---- run --------------------------------------------------------------
model = DrivenZakharov(2, N, L, E_DP, mu=me_over_mp, Ti_over_Te=1.0, Gamma_c=Gamma_c_RN,
                       k_c=k_c_RN, nu_s=nu_s_def, wdot=WDOT, t_cross=T_CROSS, use_gpu=True)
model.seed_noise(Ws0, seed=SEED)

wall0 = time.time()
out = model.run(T_END, DT, diag_every=DIAG_EVERY, progress_every=100000)
if not np.all(np.isfinite(out['Q_in'])):
    raise FloatingPointError(f'non-finite deposit in the sweep from {X_START} Delta_th')

keys = ('t', 'W0', 'Ws', 'P_in', 'P_loss', 'Q_in', 'Q_loss', 'budget_err', 'nu_rms')
OUT.parent.mkdir(parents=True, exist_ok=True)
np.savez(OUT, E_DP=E_DP, wdot=WDOT, t_cross=T_CROSS, Delta_th=DELTA_TH, Q_lin=Q_LIN, Ws0=Ws0,
         seed=SEED, x_start=X_START, **{key: out[key] for key in keys})

print(f'start {X_START:+.2f} Delta_th, Ws0 = {Ws0:.0e}, seed {SEED}: f = '
      f'{out["Q_in"][-1]/Q_LIN:.4f}, max W0/Q_lin = {out["W0"].max()/Q_LIN:.3f}, '
      f'budget_err/Q_in = {out["budget_err"][-1]/out["Q_in"][-1]:+.1e}, wall '
      f'{(time.time() - wall0)/3600:.2f} h', flush=True)
print(f'Wrote {OUT}', flush=True)

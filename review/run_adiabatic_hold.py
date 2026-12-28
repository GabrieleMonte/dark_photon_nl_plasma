"""
Is the quiet plasma below the resonance stable when the drive arrives adiabatically?

The cold branch of the detuning scan switches the drive on suddenly at fixed detuning, so the
pump beats between 0 and E_DP^2/Delta^2 (mean E_DP^2/(2 Delta^2)); a slow sweep instead carries
the adiabatic pump E_DP^2/(4 Delta^2). This script sweeps the detuning slowly from X_START to
X_HOLD (both in zeta_ref), then holds it there, and records whether the sidebands grow.

Configuration through the environment (one run per process):
  HOLD_X   detuning at which the sweep stops, Delta/zeta_ref (default -1.0)
  HOLD_T   hold time [1/omega_p] (default 3e5)

Units: x [lambda_De], t [1/omega_p], Delta and zeta [omega_p], energies [W_*], P [omega_p W_*].
Output: review/out/hold_x{x:+.2f}.npz with the diagnostic series (every 10 steps).
"""

import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

from zakharov import DrivenZakharov, me_over_mp, Gamma_c_RN, k_c_RN, nu_s_def


# ---- configuration --------------------------------------------------
X_HOLD = float(os.environ.get('HOLD_X', '-1.0'))
T_HOLD = float(os.environ.get('HOLD_T', '3e5'))          # [1/omega_p]
X_START = -6.0                                           # start of the ramp [zeta_ref]
T_RAMP = 1e5                                             # ramp time [1/omega_p]
N, L, E_DP = 256, 512.0, 1e-4                            # the scan grid (dx = 2)
ZETA_REF = 6.9e-4                                        # scan reference |zeta| [omega_p]
DT, SEED, Ws0 = 1.0, 0, 1e-12                            # as the 2D scan
OUT = ROOT / 'review' / 'out' / f'hold_x{X_HOLD:+.2f}.npz'

if not X_START < X_HOLD < 0:
    raise ValueError(f'HOLD_X must lie between {X_START} and 0; got {X_HOLD}')
WDOT = (X_HOLD - X_START)*ZETA_REF/T_RAMP                # ramp rate [omega_p^2]


class RampHoldZakharov(DrivenZakharov):
    """Detuning swept linearly from X_START to X_HOLD over T_RAMP, then held (continuous
    drive phase)."""

    def phase(self, t):
        Delta_start, Delta_hold = X_START*ZETA_REF, X_HOLD*ZETA_REF
        if t <= T_RAMP:
            return Delta_start*t + 0.5*WDOT*t**2
        return Delta_start*T_RAMP + 0.5*WDOT*T_RAMP**2 + Delta_hold*(t - T_RAMP)


# ---- run --------------------------------------------------------------
model = RampHoldZakharov(2, N, L, E_DP, mu=me_over_mp, Ti_over_Te=1.0, Gamma_c=Gamma_c_RN,
                         k_c=k_c_RN, nu_s=nu_s_def, use_gpu=True)
model.seed_noise(Ws0, seed=SEED)
out = model.run(T_RAMP + T_HOLD, DT, diag_every=10, progress_every=50000)

hold = out['t'] > T_RAMP
W0_adiabatic = E_DP**2/(4*(X_HOLD*ZETA_REF)**2)
OUT.parent.mkdir(parents=True, exist_ok=True)
np.savez(OUT, x_hold=X_HOLD, t_ramp=T_RAMP, wdot=WDOT, zeta_ref=ZETA_REF, E_DP=E_DP,
         **{key: out[key] for key in ('t', 'W0', 'Ws', 'P_in', 'nu_rms')})
print(f'hold at x = {X_HOLD:+.2f}: <W0> = {out["W0"][hold].mean():.3e} (adiabatic '
      f'{W0_adiabatic:.3e}), W0 range {out["W0"][hold].min():.3e}..{out["W0"][hold].max():.3e}, '
      f'Ws start/end of hold {out["Ws"][hold][0]:.2e}/{out["Ws"][-1]:.2e}, '
      f'max nu_rms {out["nu_rms"].max():.2e}', flush=True)
print(f'Wrote {OUT}', flush=True)

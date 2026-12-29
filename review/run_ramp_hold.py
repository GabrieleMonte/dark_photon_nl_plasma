"""
Ignition of the quiet plasma below the resonance when the drive arrives adiabatically.

A slow sweep carries the adiabatic pump |E_0|^2 = E_DP^2/(4 Delta^2) towards the resonance.
Linear theory (check_ignition_threshold.py) says that pump is stable against sidebands until
|Delta| < (E_DP/8)^(2/3) in an infinite box, and until the longest box mode goes unstable in a
finite one. This script ramps the detuning from X_START to X_HOLD in two stages (fast far from
the resonance, slow near it, so the pump stays adiabatic), then holds it, and records the
sideband energies of the lowest modes along the pump.

Workflow:
  1. Ramp X_START -> X_SLOW at WDOT_FAST, then X_SLOW -> X_HOLD at WDOT_SLOW.
  2. Hold for T_HOLD; diagnostics every DIAG_EVERY steps, mode energies every CHUNK steps.
  3. Save the series; print the late-half mean power and the pump against its adiabatic value.

Configuration through the environment (one run per process):
  RH_X     detuning of the hold, Delta/zeta_ref, between X_SLOW and 0 (default -0.65)
  RH_T     hold time [1/omega_p] (default 3e5)
  RH_L     box size [lambda_De], with dx = 2 (default 512)
  RH_SEED  seed of the initial noise (default 0 in 2D, 1 in 3D)
  RH_NDIM  2 (default: the 2D holds, unchanged) or 3. 3D uses the 3D scan's settings: N = 256
           at L = 512, dt = 2, seed 1, zeta_ref = 4.64e-4 (Z3long late half); x is in units of
           that zeta_ref. The 3D box threshold is x = -1.019 (next_runs/ignition_threshold_3d.txt)

Units: x [lambda_De], t [1/omega_p], Delta and zeta [omega_p], energies [W_*], P [omega_p W_*].
Output: review/out/rhold_x{x:+.2f}_L{L:.0f}_seed{seed}.npz (2D),
        review/out/rhold3d_x{x:+.2f}_L{L:.0f}_seed{seed}.npz (3D)
  t, W0, Ws, P_in, P_loss, nu_rms   diagnostic series
  t_mode, W_mode                    energy of the sideband pairs +-m along the pump, m = 1..M_MAX
  x_hold, t_ramp, zeta_ref, E_DP, L, N, wdot_fast, wdot_slow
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
NDIM = int(os.environ.get('RH_NDIM', '2'))
if NDIM not in (2, 3):
    raise ValueError(f'RH_NDIM must be 2 or 3; got {NDIM}')
X_HOLD = float(os.environ.get('RH_X', '-0.65'))          # hold detuning [zeta_ref]
T_HOLD = float(os.environ.get('RH_T', '3e5'))            # [1/omega_p]
L = float(os.environ.get('RH_L', '512'))                 # [lambda_De]
SEED = int(os.environ.get('RH_SEED', '0' if NDIM == 2 else '1'))

E_DP = 1e-4                                              # as the 2D detuning scan
if NDIM == 2:
    ZETA_REF = 6.9e-4                                    # scan reference |zeta| [omega_p]
    DT = 1.0                                             # as the 2D scan [1/omega_p]
else:
    ZETA_REF = 4.64e-4                                   # 3D |zeta|, Z3long late half [omega_p]
    DT = 2.0                                             # as the 3D scan and Z3long
X_START, X_SLOW = -6.0, -1.5                             # ramp stages [zeta_ref]
WDOT_FAST, WDOT_SLOW = 3.45e-8, 1e-8                     # ramp rates [omega_p^2]
Ws0 = 1e-12                                              # as the scans [W_*]
DIAG_EVERY, CHUNK = 10, 2000                             # steps
M_MAX = 6                                                # sideband pairs recorded

N = int(round(L/2))
if abs(L/N - 2.0) > 1e-12:
    raise ValueError(f'RH_L must be an even number of lambda_De (dx = 2); got {L}')
if not X_SLOW < X_HOLD < 0:
    raise ValueError(f'RH_X must lie between {X_SLOW} and 0; got {X_HOLD}')
if not (np.isfinite(T_HOLD) and T_HOLD > 0):
    raise ValueError(f'RH_T must be positive and finite [1/omega_p]; got {T_HOLD}')

T_FAST = (X_SLOW - X_START)*ZETA_REF/WDOT_FAST           # end of stage 1 [1/omega_p]
T_RAMP = T_FAST + (X_HOLD - X_SLOW)*ZETA_REF/WDOT_SLOW   # end of stage 2 [1/omega_p]
DIM_TAG = '' if NDIM == 2 else f'{NDIM}d'                 # 2D file names unchanged
OUT = ROOT / 'review' / 'out' / f'rhold{DIM_TAG}_x{X_HOLD:+.2f}_L{L:.0f}_seed{SEED}.npz'


class TwoStageHoldZakharov(DrivenZakharov):
    """Detuning ramped X_START -> X_SLOW -> X_HOLD at two rates, then held; the drive phase
    is continuous."""

    def phase(self, t):
        D_start, D_slow, D_hold = X_START*ZETA_REF, X_SLOW*ZETA_REF, X_HOLD*ZETA_REF
        if t <= T_FAST:
            return D_start*t + 0.5*WDOT_FAST*t**2

        phi_fast = D_start*T_FAST + 0.5*WDOT_FAST*T_FAST**2
        if t <= T_RAMP:
            s = t - T_FAST
            return phi_fast + D_slow*s + 0.5*WDOT_SLOW*s**2

        s = T_RAMP - T_FAST
        phi_ramp = phi_fast + D_slow*s + 0.5*WDOT_SLOW*s**2
        return phi_ramp + D_hold*(t - T_RAMP)


def mode_pair_energies(model):
    """Energy [W_*] of the sideband pairs +-m along the pump (component 0, axis 0)."""
    xp = model.xp
    pairs = []
    for m in range(1, M_MAX + 1):
        plus = model.E_hat[(0, m) + (0,)*(model.ndim - 1)]
        minus = model.E_hat[(0, -m) + (0,)*(model.ndim - 1)]
        pairs.append(float(xp.abs(plus)**2 + xp.abs(minus)**2))
    return pairs


# ---- run --------------------------------------------------------------
model = TwoStageHoldZakharov(NDIM, N, L, E_DP, mu=me_over_mp, Ti_over_Te=1.0, Gamma_c=Gamma_c_RN,
                             k_c=k_c_RN, nu_s=nu_s_def, use_gpu=True)
model.seed_noise(Ws0, seed=SEED)

keys = ('t', 'W0', 'Ws', 'P_in', 'P_loss', 'nu_rms')
series = {key: [] for key in keys}
t_mode, W_mode = [model.t], [mode_pair_energies(model)]
t_end = T_RAMP + T_HOLD
n_chunks = int(np.ceil(t_end/(CHUNK*DT)))
wall0 = time.time()

for i in range(n_chunks):
    t_next = min((i + 1)*CHUNK*DT, t_end)
    if t_next <= model.t:
        continue
    out = model.run(t_next, DT, diag_every=DIAG_EVERY)
    for key in keys:
        series[key].append(out[key])
    t_mode.append(model.t)
    W_mode.append(mode_pair_energies(model))

    if (i + 1) % 25 == 0:
        rate = (i + 1)*CHUNK/(time.time() - wall0)
        print(f'  t = {model.t:.3e} of {t_end:.3e}, Ws = {out["Ws"][-1]:.2e}, '
              f'{rate:.0f} steps/s', flush=True)

series = {key: np.concatenate(val) for key, val in series.items()}
if not np.all(np.isfinite(series['W0'])):
    raise FloatingPointError(f'non-finite pump energy in the hold at x = {X_HOLD}')

# ---- save and summarise ---------------------------------------------
OUT.parent.mkdir(parents=True, exist_ok=True)
np.savez(OUT, x_hold=X_HOLD, t_ramp=T_RAMP, t_fast=T_FAST, zeta_ref=ZETA_REF, E_DP=E_DP, L=L, N=N,
         seed=SEED, wdot_fast=WDOT_FAST, wdot_slow=WDOT_SLOW, t_mode=np.array(t_mode),
         W_mode=np.array(W_mode), **series)

hold = series['t'] > T_RAMP
late = series['t'] > T_RAMP + 0.5*T_HOLD
W0_adiabatic = E_DP**2/(4*(X_HOLD*ZETA_REF)**2)
print(f'hold at x = {X_HOLD:+.2f}, L = {L:.0f}: W0 at start of hold '
      f'{series["W0"][hold][:200].mean():.3e} (adiabatic {W0_adiabatic:.3e}), Ws start/end of '
      f'hold {series["Ws"][hold][0]:.2e}/{series["Ws"][-1]:.2e}, late-half <P_in> = '
      f'{series["P_in"][late].mean():.3e}, max nu_rms {series["nu_rms"].max():.2e}, wall '
      f'{(time.time() - wall0)/3600:.2f} h', flush=True)
print(f'Wrote {OUT}', flush=True)

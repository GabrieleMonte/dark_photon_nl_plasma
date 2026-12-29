"""
Swept resonance with accumulated heat and the relativistic shift (review finding 1).

The shifted runs of the repository (Zrel-*) are Compton-balanced: the temperature follows the
local power. After recombination (the Lyman-alpha case, z = 2-6) nothing removes the heat
during the crossing, so it accumulates and the shift of the Langmuir frequency only grows.
This script repeats a production sweep with HeatedZakharov, relax_rate = 0, and

    C = Q_lin/DTHETA_LIN            heat capacity [W_*0]: the full linear deposit would heat
                                    the plasma by DTHETA_LIN (0.4, as 1 eV per baryon at 1e4 K)
    rel_shift = R zeta0/DTHETA_LIN  so that the full linear deposit shifts the resonance by
                                    R linewidths (R ~ 9 on the linear Lyman-alpha curve)

Quasi-static expectation: the effective detuning moves at wdot (1 + R g/pi), g = 2 zeta0 P/E^2
the line profile, so f(R) = (1/pi) int g/(1 + R g/pi) dx, which tends to span/R for a line
of span [zeta0] (check_accumulated_shift.py).

Configuration through the environment (one run per process):
  ACC_POINT   'Zh' (default), 'ZhA25' or 'Zw3e-5': drive, sweep and grid, see POINTS
  ACC_R       shift of the full linear deposit over the linewidth (0 = no shift, no heating)
  ACC_SEED    seed of the sideband noise (default 0)
  ACC_OUT_DIR output directory (default review/out; a Slurm job points it to scratch)

Units: x [lambda_De], t [1/omega_p], Delta and zeta [omega_p], energies [W_*], P [omega_p W_*].
The run advances in N_CHUNKS chunks and writes a checkpoint after each, so an interrupted
run resumes from the last chunk.

Output: OUT_DIR/acc_{point}_R{R:g}_seed{seed}.npz with the diagnostic series (every
DIAG_EVERY steps, columns of HeatedZakharov.diag_keys) and the run parameters; while running,
{stem}.ckpt.npz (state) and {stem}_part.npz (diagnostics so far, with the time ckpt_t and
count ckpt_chunk of the checkpoint written just before it), removed at the end. A resume whose
checkpoint time disagrees with ckpt_t stops with a RuntimeError (the job was cut between the
two writes); part files without ckpt_t (older runs) resume with a warning.
"""

import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

from zakharov import HeatedZakharov, me_over_mp, Gamma_c_RN, k_c_RN, nu_s_def, savez_atomic


# ---- configuration --------------------------------------------------
POINT = os.environ.get('ACC_POINT', 'Zh')
R = float(os.environ.get('ACC_R', '9'))
SEED = int(os.environ.get('ACC_SEED', '0'))

# point -> E_DP, wdot [omega_p^2], window (X_lo, X_hi) [omega_p], zeta0 [omega_p], N,
#          L [lambda_De], dt [1/omega_p]. Each repeats a production sweep (run_zakharov.py):
#   Zh      E_DP = 3e-4, A = 12.6 (references: Zh, Zh-s1, Zh-s2)
#   ZhA25   the same four times slower, A = 25 (no reference: run R = 0 as well); dt = 2
#   Zw3e-5  E_DP = 3e-5, A = 5.6 (references: Zw3e-5-A6, Zw3e-5-A6-s1)
ZETA_3E4 = 1.264e-3            # 2D |zeta| at 3e-4 (Z3d-2d-fixed, late half) [omega_p]
ZETA_3E5 = 2.639e-4            # 2D |zeta| at 3e-5 (Zw3e-5-fixed, late half) [omega_p]
POINTS = {
    'Zh': (3e-4, 1e-8, (-1.5*ZETA_3E4, 3*ZETA_3E4), ZETA_3E4, 256, 512.0, 1.0),
    'ZhA25': (3e-4, 2.5e-9, (-1.5*ZETA_3E4, 3*ZETA_3E4), ZETA_3E4, 256, 512.0, 2.0),
    'Zw3e-5': (3e-5, 2.2e-9, (-1.8e-3, 1.8e-3), ZETA_3E5, 768, 1536.0, 2.0),
}
DTHETA_LIN = 0.4               # heating by the full linear deposit, (theta - 1)
THETA_TOL = 1e-5               # operators rebuilt when theta moves by 0.001%
Ws0 = 1e-12                    # seed sideband energy [W_*], as run_zakharov.py
DIAG_EVERY = 10                # steps
N_CHUNKS = 20                  # checkpoints per run
OUT_DIR = Path(os.environ.get('ACC_OUT_DIR') or ROOT / 'review' / 'out')

if POINT not in POINTS:
    raise ValueError(f'unknown ACC_POINT {POINT!r}; choose one of {sorted(POINTS)}')
if not (np.isfinite(R) and R >= 0):
    raise ValueError(f'ACC_R must be finite and >= 0; got {R}')

E_DP, wdot, (X_lo, X_hi), zeta0, N, L, dt = POINTS[POINT]
Q_lin = np.pi*E_DP**2/(2*wdot)                           # [W_*]
t_cross, T_end = -X_lo/wdot, (X_hi - X_lo)/wdot          # [1/omega_p]
heat_capacity = Q_lin/DTHETA_LIN if R > 0 else np.inf    # [W_*0]
rel_shift = R*zeta0/DTHETA_LIN                           # [omega_p] per unit (theta - 1)
OUT = OUT_DIR / f'acc_{POINT}_R{R:g}_seed{SEED}.npz'
CKPT = OUT.with_name(OUT.stem + '.ckpt.npz')
PART = OUT.with_name(OUT.stem + '_part.npz')

# ---- run --------------------------------------------------------------
model = HeatedZakharov(2, N, L, E_DP, mu=me_over_mp, Ti_over_Te=1.0, Gamma_c=Gamma_c_RN,
                       k_c=k_c_RN, nu_s=nu_s_def, wdot=wdot, t_cross=t_cross, use_gpu=True,
                       heat_capacity=heat_capacity, relax_rate=0.0, rel_shift=rel_shift,
                       theta_tol=THETA_TOL)
OUT_DIR.mkdir(parents=True, exist_ok=True)
if CKPT.exists() and PART.exists():
    model.load_state(CKPT)
    with np.load(PART) as part:
        diag = {key: list(part[key]) for key in model.diag_keys}
        t_part = float(part['ckpt_t']) if 'ckpt_t' in part.files else None
        n_ckpt = int(part['ckpt_chunk']) if 'ckpt_chunk' in part.files else 0
    if t_part is None:
        print(f'  WARNING: {PART.name} predates the checkpoint-time record; cannot check that '
              f'it matches {CKPT.name} (t = {model.t:.1f}/omega_p); resuming anyway', flush=True)
    elif abs(t_part - model.t) > 1e-9*max(1.0, abs(model.t)):
        raise RuntimeError(f'{CKPT.name} is at t = {model.t:.6f}/omega_p but {PART.name} was '
                           f'written with the checkpoint at t = {t_part:.6f} (chunk {n_ckpt}): '
                           f'the job stopped between the two writes. Delete both files to '
                           f'restart the run from t = 0, or restore a matching pair')
    print(f'{OUT.stem}: resumed at t = {model.t:.1f}/omega_p', flush=True)
else:
    model.seed_noise(Ws0, seed=SEED)
    diag = {key: [] for key in model.diag_keys}
    n_ckpt = 0
n_steps = int(round((T_end - model.t)/dt))
print(f'{OUT.stem}: E_DP = {E_DP:g}, wdot = {wdot:g}, A = {zeta0/np.sqrt(wdot):.1f}, '
      f'Q_lin = {Q_lin:.4g} W_*, C = {heat_capacity:.4g} W_*, rel_shift = {rel_shift:.4g}, '
      f'{n_steps} steps', flush=True)

wall0 = time.time()
T_chunk = T_end/N_CHUNKS
while model.t < T_end - 0.5*dt:
    chunk = model.run(min(model.t + T_chunk, T_end), dt, diag_every=DIAG_EVERY)
    for key in model.diag_keys:
        diag[key].extend(chunk[key])
    model.save_state(CKPT)
    n_ckpt += 1
    savez_atomic(PART, ckpt_t=model.t, ckpt_chunk=n_ckpt,
                 **{key: np.array(val) for key, val in diag.items()})
    print(f'  t = {model.t:11.1f}  Q_in/Q_lin = {diag["Q_in"][-1]/Q_lin:.4f}  theta - 1 = '
          f'{diag["theta"][-1] - 1:.4f}  [{(time.time() - wall0)/60:.0f} min]', flush=True)
out = {key: np.array(val) for key, val in diag.items()}

# ---- save and report ---------------------------------------------------
f = out['Q_in'][-1]/Q_lin
theta_end = out['theta'][-1]
closure = heat_capacity*(theta_end - 1)/out['Q_loss'][-1] - 1 if R > 0 else 0.0
np.savez(OUT, point=POINT, R=R, seed=SEED, E_DP=E_DP, wdot=wdot, t_cross=t_cross,
         zeta0=zeta0, Q_lin=Q_lin, heat_capacity=heat_capacity, rel_shift=rel_shift, dt=dt,
         N=N, L=L, **{key: out[key] for key in model.diag_keys})
print(f'{OUT.stem}: f = {f:.4f}, theta_end - 1 = {theta_end - 1:.4f}, final shift = '
      f'{rel_shift*(theta_end - 1)/zeta0:.2f} zeta0, max W0/Q_lin = {out["W0"].max()/Q_lin:.3f}, '
      f'budget_err/Q_in = {out["budget_err"][-1]/out["Q_in"][-1]:+.1e}, heat closure '
      f'{closure:+.1e}, wall {(time.time() - wall0)/3600:.2f} h', flush=True)
CKPT.unlink()
PART.unlink()
print(f'Wrote {OUT}', flush=True)

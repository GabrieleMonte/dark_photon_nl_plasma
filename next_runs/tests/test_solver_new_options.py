"""
Test of the two new options of python/zakharov.py (working tree), CPU only.

Drive envelope (DrivenZakharov T_on, envelope(t), use_envelope):
  1. s(t) = sin^2(pi t/(2 T_on)) for t < T_on and 1 after; T_on = 0 leaves use_envelope off.
  2. The energy budget closes with the envelope on (drive term and P_in carry the same s), at
     the level of the run without it (the trapezoid Q_in leaves ~1e-7 in both).
  3. A constant envelope s = 1/2 (subclass) reproduces the run at E_DP/2 to rounding (1e-12).
  4. After T_on the envelope run follows the same equations as the plain one: a run from the
     envelope run's state at t > T_on with use_envelope switched off is bit-identical.
Shift reference (HeatedZakharov theta_ref, set_shift):
  5. Switching the shift on mid-run with set_shift(r) gives a Langmuir operator whose k = 0
     entry is i r (theta - theta_sw) (minus the collisional damping), zero at the switch.
  6. A checkpoint after the switch stores theta_ref and rel_shift; a fresh solver built with
     rel_shift = 0 that loads it continues bit-identically to the uninterrupted run.
  7. Default runs, and runs built with rel_shift > 0 and theta_ref = 1 (Zrel), write no
     theta_ref key (checkpoint contents unchanged).
Grid: 2D N = 32, L = 64, E_DP = 3e-4, dt = 2. Units: t [1/omega_p], energies [W_*].
Run: module load python/3.13-26.11.0; python next_runs/tests/test_solver_new_options.py
"""

import tempfile
from pathlib import Path

import numpy as np

from _sandbox import Checks, REPO, load_module

zk = load_module(REPO / 'python' / 'zakharov.py', 'zakharov_work')
check = Checks('zakharov.py: drive envelope and shift reference')
GRID = (2, 32, 64.0, 3e-4)
SWEEP = dict(wdot=1e-7, t_cross=1.5e4, use_gpu=False)
DT, T_ON = 2.0, 4e3

# ---- 1. envelope values -------------------------------------------------
m = zk.DrivenZakharov(*GRID, T_on=T_ON, **SWEEP)
s_vals = [m.envelope(t) for t in (0.0, T_ON/2, T_ON, 2*T_ON)]
check(np.allclose(s_vals, [0.0, 0.5, 1.0, 1.0], rtol=0, atol=1e-15) and m.use_envelope,
      'envelope s(0), s(T_on/2), s(T_on), s(2 T_on) = 0, 1/2, 1, 1', str(s_vals))
check(not zk.DrivenZakharov(*GRID, **SWEEP).use_envelope, 'T_on = 0: envelope off')

# ---- 2. budget with the envelope ------------------------------------------
runs = {}
for T_on in (0.0, T_ON):
    m = zk.DrivenZakharov(*GRID, T_on=T_on, **SWEEP)
    m.seed_noise(1e-12, seed=0)
    runs[T_on] = (m, m.run(8e3, DT, diag_every=10))
err = {T_on: abs(out['budget_err']).max()/abs(out['Q_in']).max() for T_on, (_, out) in runs.items()}
check(err[T_ON] < 1e-5 and err[T_ON] <= 3*err[0.0],
      'energy budget closes with the envelope', f'max|budget_err|/max|Q_in| = {err[T_ON]:.1e} '
      f'(no envelope {err[0.0]:.1e})')
early = runs[T_ON][1]['t'] < T_ON/4
ratio = np.abs(runs[T_ON][1]['W0'][early]).max()/np.abs(runs[0.0][1]['W0'][early]).max()
check(ratio < 0.05, 'pump suppressed early in the switch-on', f'max W0 ratio {ratio:.2e}')


# ---- 3. constant envelope 1/2 = half the drive ----------------------------
class HalfDrive(zk.DrivenZakharov):
    def envelope(self, t):
        return 0.5


half = HalfDrive(*GRID, **SWEEP)
half.use_envelope = True
ref = zk.DrivenZakharov(GRID[0], GRID[1], GRID[2], GRID[3]/2, **SWEEP)
for model in (half, ref):
    model.seed_noise(1e-12, seed=0)
out_half, out_ref = half.run(4e3, DT), ref.run(4e3, DT)
dev = max(np.max(np.abs(out_half[k] - out_ref[k]))/max(np.max(np.abs(out_ref[k])), 1e-300)
          for k in ('W0', 'Ws', 'P_in', 'Q_in'))
check(dev < 1e-12, 'constant s = 1/2 equals E_DP/2 (drive and P_in)', f'max rel. dev. {dev:.1e}')

# ---- 4. after T_on the envelope is inert -----------------------------------
with tempfile.TemporaryDirectory() as tmp:
    ckpt = Path(tmp) / 'env.ckpt.npz'
    m_env = runs[T_ON][0]
    m_env.save_state(ckpt)
    m_off = zk.DrivenZakharov(*GRID, **SWEEP)
    m_off.load_state(ckpt)
    out_on, out_off = m_env.run(1.2e4, DT), m_off.run(1.2e4, DT)
    check(all(np.array_equal(out_on[k], out_off[k]) for k in out_on),
          'after T_on: envelope run = plain run from the same state (bit-identical)')

# ---- 5-7. shift reference ---------------------------------------------------
HEAT = dict(heat_capacity=0.01, relax_rate=0.0, nu_ei0=1e-3, theta_tol=1e-6)
R_SHIFT = 0.05
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    m = zk.HeatedZakharov(*GRID, rel_shift=0.0, **HEAT, **SWEEP)
    m.seed_noise(1e-2, seed=0)
    m.run(400, DT)
    m.save_state(tmp / 'default.ckpt.npz')
    theta_sw = m.theta
    m.set_shift(R_SHIFT)
    gamma0 = 0.5*m.nu_ei0*m.theta**-1.5
    lin0 = complex(m.lin_E[m.origin])
    check(m.theta_ref == theta_sw and abs(lin0 + gamma0) < 1e-15,
          'set_shift: shift zero at the switch', f'theta_sw - 1 = {theta_sw - 1:.3e}, '
          f'lin_E(k=0) = {lin0:.3e}')
    m.save_state(tmp / 'switched.ckpt.npz')
    out_a = m.run(m.t + 600, DT)
    lin0 = complex(m.lin_E[m.origin])
    theta_ops = m._theta_ops
    expect = 1j*R_SHIFT*(theta_ops - theta_sw) - 0.5*m.nu_ei0*theta_ops**-1.5
    check(abs(lin0 - expect) < 1e-15 and theta_ops > theta_sw,
          'after heating: lin_E(k=0) = i rel_shift (theta - theta_sw) - gamma_ei',
          f'shift = {R_SHIFT*(theta_ops - theta_sw):.3e} omega_p')

    with np.load(tmp / 'switched.ckpt.npz') as data:
        stored = (float(data['theta_ref']), float(data['rel_shift'])) if 'theta_ref' in data \
            else None
    check(stored == (theta_sw, R_SHIFT), 'checkpoint after the switch stores theta_ref and '
          'rel_shift', str(stored))
    m2 = zk.HeatedZakharov(*GRID, rel_shift=0.0, **HEAT, **SWEEP)
    m2.load_state(tmp / 'switched.ckpt.npz')
    out_b = m2.run(m2.t + 600, DT)
    check(all(np.array_equal(out_a[k], out_b[k]) for k in out_a)
          and np.array_equal(m.E_hat, m2.E_hat),
          'resume after the switch is bit-identical to the uninterrupted run')

    zrel = zk.HeatedZakharov(*GRID, rel_shift=R_SHIFT, **HEAT, **SWEEP)
    zrel.seed_noise(1e-2, seed=0)
    zrel.run(200, DT)
    zrel.save_state(tmp / 'zrel.ckpt.npz')
    with np.load(tmp / 'default.ckpt.npz') as d1, np.load(tmp / 'zrel.ckpt.npz') as d2:
        check('theta_ref' not in d1.files and 'theta_ref' not in d2.files,
              'no theta_ref in default or Zrel-type checkpoints', f'{sorted(d2.files)}')

check.done()

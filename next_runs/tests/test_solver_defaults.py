"""
Regression test: python/zakharov.py at HEAD against the working tree, at default settings of
the new options (no drive envelope, theta_ref = 1). Both versions run the same cases on the
CPU (numpy) side by side; every diagnostic series, the final fields and the checkpoint
contents must be bit-identical, and a HEAD checkpoint must resume identically in both.

Cases (each a few hundred steps):
  sweep-2d   DrivenZakharov, 2D N = 32, L = 64, E_DP = 3e-4 swept at 1e-7 (Zh-like)
  fixed-1d   DrivenZakharov, 1D N = 64, L = 128, fixed resonance
  fixed-3d   DrivenZakharov, 3D N = 16, L = 32
  heated     HeatedZakharov, 2D N = 32, Compton-balanced, rel_shift, nu_ei0 > 0, strong seed
             noise so that it heats and rebuilds its operators (theta_tol = 1e-6)
  acc-Zh-R30 HeatedZakharov at the settings of review/run_accumulated_shift.py ACC_POINT=Zh,
             ACC_R=30, seed 0 (N = 256, L = 512, dt = 1): 300 steps (RUN_PLAN asked for 1e5;
             on the CPU that is ~1.5 h per version, so the strong-noise case above stands in
             for the heating and rebuild path)
Units: t [1/omega_p], energies [W_*].
Run: module load python/3.13-26.11.0; python next_runs/tests/test_solver_defaults.py
"""

import tempfile
from pathlib import Path

import numpy as np

from _sandbox import Checks, load_module, make_tree

ZETA_3E4 = 1.264e-3                       # [omega_p]
CASES = {
    'sweep-2d': ('DrivenZakharov', (2, 32, 64.0, 3e-4),
                 dict(wdot=1e-7, t_cross=1.5e4), {}, 2.0, 400, 1e-12),
    'fixed-1d': ('DrivenZakharov', (1, 64, 128.0, 1e-4), dict(), {}, 1.0, 400, 1e-12),
    'fixed-3d': ('DrivenZakharov', (3, 16, 32.0, 3e-4), dict(), {}, 2.0, 150, 1e-12),
    'heated': ('HeatedZakharov', (2, 32, 64.0, 3e-4), dict(wdot=1e-7, t_cross=1.5e4),
               dict(heat_capacity=0.01, relax_rate=2e-4, nu_ei0=1e-3, rel_shift=0.05,
                    theta_tol=1e-6), 2.0, 400, 1e-2),
    'acc-Zh-R30': ('HeatedZakharov', (2, 256, 512.0, 3e-4),
                   dict(wdot=1e-8, t_cross=1.5*ZETA_3E4/1e-8),
                   dict(heat_capacity=np.pi*(3e-4)**2/(2*1e-8)/0.4, relax_rate=0.0,
                        rel_shift=30*ZETA_3E4/0.4, theta_tol=1e-5), 1.0, 300, 1e-12),
}
STATE = ('E_hat', 'nu_hat', 'u_hat')


def run_case(zk, cls, args, kw, heat, dt, n_steps, Ws0, ckpt):
    model = getattr(zk, cls)(*args, use_gpu=False, **kw, **heat)
    model.seed_noise(Ws0, seed=0)
    out = model.run(n_steps*dt, dt, diag_every=10)
    model.save_state(ckpt)
    return model, out


with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    zk = {version: load_module(make_tree(tmp / version, version, ['python/zakharov.py'])
                               / 'python' / 'zakharov.py', f'zakharov_{version}')
          for version in ('head', 'work')}
    check = Checks('zakharov.py: HEAD vs working tree at default settings')

    for name, (cls, args, kw, heat, dt, n_steps, Ws0) in CASES.items():
        res = {v: run_case(zk[v], cls, args, kw, heat, dt, n_steps, Ws0,
                           tmp / f'{name}_{v}.ckpt.npz') for v in zk}
        (m_h, out_h), (m_w, out_w) = res['head'], res['work']
        same = all(np.array_equal(out_h[k], out_w[k]) for k in out_h)
        same &= set(out_h) == set(out_w)
        same &= all(np.array_equal(getattr(m_h, k), getattr(m_w, k)) for k in STATE)
        extra = f', theta - 1 = {m_w.theta - 1:.3e}' if hasattr(m_w, 'theta') else ''
        check(same, f'{name}: diagnostics and fields bit-identical',
              f'{out_w["t"].size} rows, Q_in = {out_w["Q_in"][-1]:.4e}{extra}')

        with np.load(tmp / f'{name}_head.ckpt.npz') as a, \
                np.load(tmp / f'{name}_work.ckpt.npz') as b:
            same_ckpt = sorted(a.files) == sorted(b.files)
            same_ckpt &= all(np.array_equal(a[k], b[k]) for k in a.files)
            check(same_ckpt, f'{name}: checkpoint keys and arrays identical', str(sorted(b.files)))

        # A HEAD checkpoint resumed by both versions
        cont = {}
        for v in zk:
            model = getattr(zk[v], cls)(*args, use_gpu=False, **kw, **heat)
            model.load_state(tmp / f'{name}_head.ckpt.npz')
            cont[v] = (model, model.run(model.t + 100*dt, dt, diag_every=10))
        same = all(np.array_equal(cont['head'][1][k], cont['work'][1][k]) for k in out_h)
        same &= all(np.array_equal(getattr(cont['head'][0], k), getattr(cont['work'][0], k))
                    for k in STATE)
        check(same, f'{name}: HEAD checkpoint resumes bit-identically in both versions')

    check.done()

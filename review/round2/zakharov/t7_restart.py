"""T7: checkpoint/restart against an uninterrupted run (DrivenZakharov and HeatedZakharov)."""
import sys
import numpy as np
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
from zakharov import DrivenZakharov, HeatedZakharov

OUT = '/tmp/claude-115361/s/359166081400/scratchpad/zakharov/t7_ckpt.npz'


def make(heated):
    kw = dict(wdot=2e-6, t_cross=1500.0, use_gpu=False)
    if heated:
        m = HeatedZakharov(2, 32, 128.0, 3e-3, heat_capacity=0.05, relax_rate=1e-3,
                           nu_ei0=1e-4, rel_shift=1e-4, theta_tol=1e-4, **kw)
    else:
        m = DrivenZakharov(2, 32, 128.0, 3e-3, **kw)
    m.seed_noise(1e-6, seed=3)
    return m


for heated in (False, True):
    a = make(heated)
    out_a = a.run(6000.0, 1.0, diag_every=100)
    b = make(heated)
    out_b1 = b.run(3000.0, 1.0, diag_every=100)
    b.save_state(OUT)
    c = make(heated)                       # fresh object, as a resumed job
    c.load_state(OUT)
    out_c = c.run(6000.0, 1.0, diag_every=100)
    dE = np.linalg.norm(c.E_hat - a.E_hat)/np.linalg.norm(a.E_hat)
    print(f'heated = {heated}: state diff {dE:.1e}; Q_in {a.Q_in:.8e} vs {c.Q_in:.8e}; '
          f'Q_loss {a.Q_loss:.8e} vs {c.Q_loss:.8e}; budget_err {out_a["budget_err"][-1]:.3e} vs '
          f'{out_c["budget_err"][-1]:.3e}; W_start {a.W_start:.3e} vs {c.W_start:.3e}'
          + (f'; theta {a.theta:.8f} vs {c.theta:.8f}; Q_cool {a.Q_cool:.6e} vs {c.Q_cool:.6e}'
             if heated else '') + f'; nu_rms {a.nu_rms():.2e}')

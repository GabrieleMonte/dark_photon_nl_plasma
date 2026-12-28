"""Deposit along a folded stationary response: Delta = x_eff + s w0(x_eff), closure line q."""
import numpy as np
from scipy.optimize import brentq

q = 0.709/(2*(1 - 0.709))


def gamma_of(x):
    return brentq(lambda g: g*(g*g + x*x)**q - 1.0, 0.0, 1.0 + 1e-12, xtol=1e-15)


xe = np.concatenate([-np.logspace(3, -4, 6000), [0.0], np.logspace(-4, 3, 6000)])
g = np.array([gamma_of(x) for x in xe])
w0 = 1.0/(g*g + xe*xe)
P = g*w0

for s in (0.0, 0.6, 1.0, 1.5, 2.0, 3.0, 14.0):
    Delta = xe + s*w0
    d = np.diff(Delta)
    mono = np.all(d > 0)
    tail = 2*0.0                                   # tails beyond |x| = 1e3 neglected (~1e-7)
    f_all = np.trapezoid(P, Delta)/np.pi
    if mono:
        print(f's={s:5.1f} single-valued: f={f_all:.4f}')
        continue
    i_a = np.flatnonzero(d < 0)[0]                 # upper fold (end of the high branch)
    i_b = np.flatnonzero(d < 0)[-1] + 1            # lower fold (start of the far branch)
    j_up = i_b + np.flatnonzero(Delta[i_b:] > Delta[i_a])[0]
    f_up = (np.trapezoid(P[:i_a + 1], Delta[:i_a + 1]) + np.trapezoid(P[j_up:], Delta[j_up:]))/np.pi
    j_dn = np.flatnonzero(Delta[:i_a + 1] < Delta[i_b])[-1]
    f_dn = (np.trapezoid(P[i_b:], Delta[i_b:]) + np.trapezoid(P[:j_dn + 1], Delta[:j_dn + 1]))/np.pi
    print(f's={s:5.1f} folded between Delta={Delta[i_b]:.2f} and {Delta[i_a]:.2f}: Jacobian '
          f'integral={f_all:.4f}; sweep towards the shift f={f_up:.3f}; against it f={f_dn:.3f}')

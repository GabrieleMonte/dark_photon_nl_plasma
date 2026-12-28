"""
Own implementation of the quasi-static Compton-balance model with a relativistic shift
(independent of analysis.quasi_static_deposit), by the parametric foldover construction.

Model (as stated in notebook 07, G6): theta - 1 = K theta^a g(u), u = x_eff theta^a,
x_eff = x + sigma (theta - 1), deposit f = (1/pi) int theta^a g(u) dx along the branch the
sweep follows (x increasing from the cold side; at a fold, jump to the next branch at the
same x).

Parametrise by u: theta(u) is the unique root of theta - 1 = K theta^a g(u) (a < 1);
x(u) = u theta^-a - sigma (theta - 1). Where x(u) is increasing the branch is followed;
where it turns back the state jumps forward in u to the next point with the same x.
"""
import numpy as np


def theta_of_g(Kg, a, n_iter=200):
    """Root theta >= 1 of theta - 1 = Kg theta^a, vectorised (bisection in log theta)."""
    Kg = np.asarray(Kg, dtype=float)
    lo = np.zeros_like(Kg)
    hi = np.log(2 + (2*Kg)**(1/(1 - a)) + 2*Kg)
    for _ in range(n_iter):
        mid = 0.5*(lo + hi)
        th = np.exp(mid)
        below = th - 1 - Kg*th**a < 0
        lo = np.where(below, mid, lo)
        hi = np.where(below, hi, mid)
    return np.exp(0.5*(lo + hi))


def deposit(D, sigma, us, gs, a, f_inf, window, n_u=400001, x_min=None, x_max=None):
    """Deposited fraction f and realised mean heating over the window, following the sweep.

    x is restricted to [x_min, x_max] (default: the scan range, as the repository does)."""
    K = D/(np.pi*f_inf/window)
    u = np.linspace(us[0], us[-1], n_u)
    g = np.interp(u, us, gs)
    th = theta_of_g(K*g, a)
    x = u*th**-a - sigma*(th - 1)
    p = th**a*g
    x_min = us[0] if x_min is None else x_min
    x_max = us[-1] if x_max is None else x_max

    f = 0.0
    heat = 0.0                      # int (theta - 1) dx
    i = 0
    n = u.size
    n_jump = 0
    while i < n - 1:
        if x[i + 1] >= x[i]:
            lo, hi = max(x[i], x_min), min(x[i + 1], x_max)
            if hi > lo:
                w = (hi - lo)
                f += 0.5*(p[i] + p[i + 1])*w
                heat += 0.5*(th[i] + th[i + 1] - 2)*w
            i += 1
        else:
            ahead = np.flatnonzero(x[i + 1:] >= x[i])
            if ahead.size == 0:
                break
            i = i + 1 + ahead[0]
            n_jump += 1
    return {'f': f/np.pi, 'D_real': heat/window, 'theta_peak': float(th.max()), 'n_jump': n_jump}

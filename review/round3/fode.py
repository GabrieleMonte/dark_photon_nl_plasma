"""Slow-sweep mean-field ODE  dE/dt = (-gamma(W) + i Delta) E - i E_DP/2, Delta = alpha t:
f = int P_in dt / Q_lin. Tests monotone, threshold and non-monotone closures."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def g_res(E, gam):
    return gam(np.exp(brentq(lambda l: 4*np.exp(l)*gam(np.exp(l))**2 - E**2, -60, 30)))

def f_ode(E, gam, A=40.0, span=60.0, g0=None):
    g0 = g0 or g_res(E, gam)
    alpha = (g0/A)**2; D0 = -span*g0; T = 2*span*g0/alpha
    def rhs(t, y):
        Ec = complex(y[0], y[1]); W = y[0]**2 + y[1]**2; D = D0 + alpha*t
        d = (-gam(W) + 1j*D)*Ec - 0.5j*E
        return [d.real, d.imag, -E*Ec.imag]
    # start on the stationary quiet response at D0
    sol = solve_ivp(rhs, (0, T), [E/(2*D0), 0.0, 0.0], rtol=1e-8, atol=1e-14, method='LSODA',
                    max_step=1.0/g0)
    tail = 2*(1/np.pi)*(1/span)           # linear-like Lorentzian tails beyond the window (upper est.)
    return sol.y[2, -1]/(np.pi*E**2/(2*alpha)), tail

E = 1.0
tests = {
 'q=1.218 (expect .6455)': (lambda W: W**1.218, None),
 'q=4 (expect .5556)': (lambda W: W**4, None),
 'step gamma0=5 at W=.1 (tanh 1e-3)': (lambda W: 5*0.5*(1+np.tanh((W-0.1)/1e-3)), None),
 'q=-0.25 decreasing (expect 1.5)': (lambda W: W**-0.25, None),
 'bistable: 0.3 + 3 W^2 exp(-(W/0.3)^2)': (lambda W: 0.3 + 3*W**2*np.exp(-(W/0.3)**2), None),
 'decr. above: 0.2*W/(1+(W/0.05)^3)+0.02': (lambda W: 0.02 + 2*W/(1+(W/0.05)**3), None),
}
for name, (gam, g0) in tests.items():
    try:
        f, tail = f_ode(E, gam)
        print(f'{name:45s} f = {f:.4f}  (window-tail size ~{tail:.3f})', flush=True)
    except Exception as ex:
        print(name, 'ERR', ex, flush=True)

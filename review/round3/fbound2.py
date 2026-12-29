"""Check 1/2 <= f <= 1: (a) parametric stationary integral over W, (b) the mean-field ODE
with a slow linear sweep (captures branch jumps for non-monotone closures)."""
import numpy as np
from scipy.integrate import solve_ivp

def f_param(E, gam, n=400001):
    # W from W_max (Delta = 0) down to tiny; Delta(W) = sqrt(E^2/4W - gamma^2)
    lw = np.linspace(-60, 20, n)
    W = np.exp(lw)[::-1]
    a2 = E**2/(4*W) - gam(W)**2
    ok = a2 >= 0
    i0 = np.argmax(ok)                       # first W (from large) with Delta real
    W, a2 = W[i0:], a2[i0:]
    D = np.sqrt(np.clip(a2, 0, None)); g = gam(W)
    if np.any(np.diff(D) < -1e-14*D.max()): mono = False
    else: mono = True
    integ = g/(g**2 + D**2)
    f = 2/np.pi*np.sum(0.5*(integ[1:]+integ[:-1])*np.diff(D))
    f += 2/np.pi*g[-1]/D[-1]                 # tail ~ gamma/Delta^2 beyond
    # theta form
    th = np.arctan2(D, g); s = -np.log(np.maximum(g, 1e-300))
    m = g > 1e-200
    fth = 1 - np.sum(0.5*(np.sin(2*th[m][1:])+np.sin(2*th[m][:-1]))*np.diff(s[m]))/np.pi
    # weighted: p(theta) = ds/(tan th dth)
    return f, fth, mono

def f_ode(E, gam, A=None, alpha=None, span=60.0):
    g0 = gam_res(E, gam)
    if alpha is None: alpha = (g0/A)**2
    D0 = -span*g0; T = 2*span*g0/alpha
    def rhs(t, y):
        Ec = y[0] + 1j*y[1]; W = abs(Ec)**2; D = D0 + alpha*t
        d = (-gam(W) + 1j*D)*Ec - 0.5j*E
        P = -E*Ec.imag
        return [d.real, d.imag, P]
    sol = solve_ivp(rhs, (0, T), [0, 0, 0], rtol=1e-9, atol=1e-12, method='LSODA', max_step=T/2e4)
    Qlin = np.pi*E**2/(2*alpha)
    # add the far tails analytically ~ linear Lorentzian: 2*(gamma/D) /pi negligible here
    return sol.y[2, -1]/Qlin, g0, alpha

def gam_res(E, gam):
    from scipy.optimize import brentq
    h = lambda lw: np.log(4*np.exp(lw)) + 2*np.log(max(gam(np.exp(lw)), 1e-300)) - 2*np.log(E)
    return gam(np.exp(brentq(h, -80, 40)))

closures = {
 'q=0.5': lambda W: W**0.5,
 'q=1.218 (p=.709)': lambda W: W**1.218,
 'q=4': lambda W: W**4,
 'floor0.05+W^1.5': lambda W: 0.05 + W**1.5,
 'saturating 2W/(1+W)': lambda W: 2*W/(1+W),
 'exp 1e-3 e^{W/0.05}': lambda W: 1e-3*np.exp(np.minimum(W/0.05, 700)),
 'tanh step w=1e-2 at .1': lambda W: 5*0.5*(1+np.tanh((W-0.1)/1e-2)),
 'tanh step w=1e-4 at .1': lambda W: 5*0.5*(1+np.tanh((W-0.1)/1e-4)),
}
for E in (0.3, 1.0, 3.0):
    print(f'--- E = {E}')
    for name, gam in closures.items():
        f, fth, mono = f_param(E, gam)
        print(f'{name:26s} f = {f:.4f} f_theta = {fth:.4f}  Delta(W) monotone: {mono}')
print('analytic 1-p/2: q=.5 ->', 1-0.5*1/2, ' q=1.218 ->', (1+1.218)/(1+2*1.218), ' q=4 ->', 5/9)

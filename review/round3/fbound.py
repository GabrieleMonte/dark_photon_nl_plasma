"""Stationary mean-field model: f = (1/pi) int gamma/(gamma^2+Delta^2) dDelta for closures gamma(W),
W = E^2/(4 (gamma(W)^2 + Delta^2)). Checks 1/2 <= f <= 1 and the weighted formula."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

def solve_W(Delta, E, gam, branch=None):
    h = lambda lw: np.log(4*np.exp(lw)*(gam(np.exp(lw))**2 + Delta**2)) - 2*np.log(E)
    lws = np.linspace(-80, 40, 4001)
    hs = np.array([h(l) for l in lws])
    idx = np.flatnonzero(np.sign(hs[1:]) != np.sign(hs[:-1]))
    roots = [np.exp(brentq(h, lws[i], lws[i+1], xtol=1e-14)) for i in idx]
    return roots

def f_of(E, gam, nD=4000, Dmax_fac=1e4):
    # Delta grid in log from tiny to large, symmetric; unique root assumed
    W0 = solve_W(0.0, E, gam)
    if len(W0) != 1: return np.nan, len(W0)
    g0 = gam(W0[0])
    Ds = np.concatenate([[0], g0*np.logspace(-6, np.log10(Dmax_fac), nD)])
    gs = []
    nroots = 1
    for D in Ds:
        r = solve_W(D, E, gam); nroots = max(nroots, len(r)); gs.append(gam(r[0]))
    gs = np.array(gs)
    integrand = gs/(gs**2 + Ds**2)
    f = 2*np.trapezoid(integrand, Ds)/np.pi
    # tail beyond Dmax: approx integral of gamma/Delta^2
    f += 2*gs[-1]/Ds[-1]/np.pi
    # weighted formula via theta and local q
    th = np.arctan2(Ds, gs)
    s = -np.log(gs)
    # p(theta) = ds/(tan th dth); compute f_w = 1 - (1/pi) int sin2th ds
    fw = 1 - np.trapezoid(np.sin(2*th[1:]), s[1:])/np.pi if False else 1 - np.sum(0.5*(np.sin(2*th[1:])+np.sin(2*th[:-1]))*np.diff(s))/np.pi
    return f, nroots, fw, th[-1]

E = 1.0
closures = {
 'power q=0.5': lambda W: W**0.5,
 'power q=2': lambda W: W**2,
 'power q=1.218(p=.709)': lambda W: W**1.218,
 'floor+power': lambda W: 0.05 + W**1.5,
 'saturating': lambda W: W/(1+W) * 2.0,
 'saturating q=2 sat': lambda W: 3*W**2/(1+W**2),
 'exponential': lambda W: 1e-3*np.exp(W/0.05),
 'smooth threshold (tanh, w=1e-3)': lambda W: 5*(0.5*(1+np.tanh((W-0.1)/1e-3))),
 'smooth threshold (tanh, w=1e-5)': lambda W: 5*(0.5*(1+np.tanh((W-0.1)/1e-5))) + 1e-12,
 'non-mono q=-0.25': lambda W: W**-0.25,
 'non-mono q=-0.4': lambda W: W**-0.4,
 'bump (decreasing above W=1)': lambda W: W**2*np.exp(-W),
}
for Eval in (0.1, 1.0, 10.0):
    print(f'--- E = {Eval}')
    for name, gam in closures.items():
        try:
            out = f_of(Eval, gam)
            print(f'{name:35s} f = {out[0]:.4f}  max roots = {out[1]}  f_theta = {out[2]:.4f}  theta_end = {out[3]:.4f}' if len(out)==4 else f'{name}: {out}')
        except Exception as ex:
            print(name, 'ERR', ex)

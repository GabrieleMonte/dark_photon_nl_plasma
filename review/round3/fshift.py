"""f with a frequency shift dw(W): W = E^2/(4(gamma^2 + (Delta - dw)^2)), branch following."""
import numpy as np
def follow(E, gam, dw, L, n=60001):
    lw = np.linspace(-30, 10, 40001); W = np.exp(lw); G = gam(W); S = dw(W)
    Ds = np.linspace(-L, L, n); prev = None; gs = np.empty(n); de = np.empty(n); nmax = 0
    for i, D in enumerate(Ds):
        h = 4*W*(G**2 + (D - S)**2) - E**2
        j = np.flatnonzero(np.sign(h[1:]) != np.sign(h[:-1]))
        roots = lw[j] - h[j]*(lw[j+1]-lw[j])/(h[j+1]-h[j]); nmax = max(nmax, len(roots))
        r = roots[0] if prev is None else roots[np.argmin(np.abs(roots - prev))]
        prev = r; gs[i] = gam(np.exp(r)); de[i] = D - dw(np.exp(r))
    return np.trapezoid(gs/(gs**2 + de**2), Ds)/np.pi + 2*gs[0]/L/np.pi, nmax
gam = lambda W: W**1.218
for k in (0.0, 0.5, 2.0, 8.0, 30.0):
    for sgn in (+1, -1):
        f, nm = follow(1.0, gam, lambda W: sgn*k*W, 40.0)
        print(f'dw = {sgn*k:+.1f} W: f = {f:.4f}, max roots = {nm}')

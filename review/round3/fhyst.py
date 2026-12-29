"""Quasi-static branch following for non-monotone gamma(W): along Delta from -L to +L track the
root of 4W(gamma^2+Delta^2)=E^2 nearest (in log W) the previous one; jumps when it disappears."""
import numpy as np
def follow(E, gam, L, n=400001):
    lw = np.linspace(-40, 15, 20001); W = np.exp(lw); G = gam(W)
    Ds = np.linspace(-L, L, n)
    Wprev = None; out_W = np.empty(n); out_g = np.empty(n); nmax = 0
    for i, D in enumerate(Ds):
        h = 4*W*(G**2 + D**2) - E**2
        j = np.flatnonzero(np.sign(h[1:]) != np.sign(h[:-1]))
        roots = lw[j] - h[j]*(lw[j+1]-lw[j])/(h[j+1]-h[j])
        nmax = max(nmax, len(roots))
        if Wprev is None: r = roots[0]
        else: r = roots[np.argmin(np.abs(roots - Wprev))]
        Wprev = r; out_W[i] = np.exp(r); out_g[i] = gam(np.exp(r))
    integ = out_g/(out_g**2 + Ds**2)
    f = np.trapezoid(integ, Ds)/np.pi + 2*out_g[0]/L/np.pi
    mono = np.all(np.diff(out_W[Ds <= 0]) >= -1e-15) and np.all(np.diff(out_W[Ds >= 0]) <= 1e-15)
    return f, nmax, mono
E = 1.0
tests = {
 'q=-0.25 decreasing (1-p/2 = 1.5)': (lambda W: W**-0.25, 200.0),
 'q=-0.4 decreasing (1-p/2 = 3.0)': (lambda W: W**-0.4, 2000.0),
 'bistable 0.3+3W^2 exp(-(W/.3)^2)': (lambda W: 0.3 + 3*W**2*np.exp(-(W/0.3)**2), 60.0),
 'bump 0.02+2W/(1+(W/.05)^3)': (lambda W: 0.02 + 2*W/(1+(W/0.05)**3), 60.0),
 'drop 0.01+ 1/(1+(W/1e-3)^2)': (lambda W: 0.01 + 1/(1+(W/1e-3)**2), 60.0),
}
for name, (gam, L) in tests.items():
    f, nmax, mono = follow(E, gam, L, n=40001)
    print(f'{name:36s} f = {f:.4f}  max #roots = {nmax}  W monotone in |Delta| on path: {mono}')

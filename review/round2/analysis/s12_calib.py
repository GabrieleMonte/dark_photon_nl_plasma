"""Empirical error of a 1.5e4-long mean of P_in and W0 at fixed resonance, from the 1e7-long
run Zlong (same grid and drive as the 2D detuning scan), against the 6-block error the scan
stores; same for the 10-block error of late_power on a 5e4 window (Z1a's late half)."""
import numpy as np
from load import by_label, load

M = by_label()
run = load(M['Zlong'])
t, P, W0 = run['t'], run['P_in'], run['W0']
m = t >= 1e5
P, W0, t = P[m], W0[m], t[m]
drow = 50.0
for Twin, nb in ((1.5e4, 6), (5e4, 10), (1.5e5, 10), (7.5e3, 6)):
    n = int(Twin/drow)
    k = P.size//n
    Pw = P[:k*n].reshape(k, n)
    means = Pw.mean(axis=1)
    berr = np.array([np.array([c.mean() for c in np.array_split(row, nb)]).std(ddof=1)/np.sqrt(nb)
                     for row in Pw])
    Wm = W0[:k*n].reshape(k, n).mean(axis=1)
    zet = 1e-4/(2*np.sqrt(Wm))
    print(f'window {Twin:.1e} ({k} windows): <P> = {means.mean():.3e}, true sd of window mean = '
          f'{means.std(ddof=1):.3e} ({means.std(ddof=1)/means.mean():.1%}); median {nb}-block '
          f'error = {np.median(berr):.3e}; ratio true/block = {means.std(ddof=1)/np.median(berr):.2f}'
          f' | zeta window sd = {zet.std(ddof=1)/zet.mean():.1%}')

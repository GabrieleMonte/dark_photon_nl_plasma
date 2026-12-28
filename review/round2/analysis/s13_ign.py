"""Ignition detunings of the A = 4.9 sweeps (forward Zp x3, reversed Zrev-2D) and slow sweeps,
in units of zeta_ref = 6.9e-4, by several criteria."""
import numpy as np
from load import by_label, load

M = by_label()
zref = 6.9e-4
for lab in ('Zp', 'Zp-s1', 'Zp-s2', 'Zrev-2D', 'ZA40', 'Z2d-w1e-9', 'Z2d-w3e-9', 'Z2d-w1e-8'):
    run = load(M[lab])
    r = M[lab]
    wd, tc = float(r['wdot']), float(r['t_cross'])
    D = wd*(run['t'] - tc)/zref
    out = []
    for thr in (1e-4, 1e-3, 3e-3):
        i = np.argmax(run['nu_rms'] > thr)
        out.append(f'nu>{thr:.0e}: {D[i]:+.2f}')
    for fr in (0.01, 0.05):
        i = np.argmax(run['Q_loss'] > fr*run['Q_in'][-1])
        out.append(f'Qloss>{fr:.0%}: {D[i]:+.2f}')
    i = np.argmax(run['Ws'] > 0.1*run['W0'])
    out.append(f'Ws>0.1W0: {D[i]:+.2f}')
    print(f'{lab:10s} ' + '  '.join(out))

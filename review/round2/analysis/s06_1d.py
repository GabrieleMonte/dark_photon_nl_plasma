"""1D sweeps: where the deposit arrives, and whether it is dissipated or stored at the end."""
import numpy as np
from load import by_label, load

M = by_label()
z1 = 5.811e-4
for lab in ('Z2d-1D-w1e-8', 'Z2d-1D-w3e-9', 'Z2d-1D-w1e-9', 'Zrev-1D'):
    run = load(M[lab])
    r = M[lab]
    wd, tc = float(r['wdot']), float(r['t_cross'])
    Ql = np.pi*1e-8/(2*abs(wd))
    D = wd*(run['t'] - tc)
    x = D/z1
    print(f'\n{lab}: f_end={run["Q_in"][-1]/Ql:.3f}  Q_loss_end/Qlin={run["Q_loss"][-1]/Ql:.3f} '
          f'W0_end/Qlin={run["W0"][-1]/Ql:.4f} Ws_end/Qlin={run["Ws"][-1]/Ql:.4f}')
    grid = np.arange(-7, 7.01, 1.0) if wd > 0 else np.arange(7, -7.01, -1.0)
    prev = None
    for xx in grid:
        k = np.argmin(np.abs(x - xx))
        q = run['Q_in'][k]/Ql
        print(f'   x={xx:+5.1f} Delta={D[k]:+.2e}  Q_in/Qlin={q:.4f}  Q_loss/Qlin='
              f'{run["Q_loss"][k]/Ql:.4f}  W0={run["W0"][k]:.2e} Ws={run["Ws"][k]:.2e} '
              f'nu_rms={run["nu_rms"][k]:.2e}' + ('' if prev is None else f'  dQ={q-prev:+.4f}'))
        prev = q
# 2D comparison: Z2d-w1e-9 late
lab = 'Z2d-w1e-9'
run = load(M[lab])
r = M[lab]
wd, tc = float(r['wdot']), float(r['t_cross'])
Ql = np.pi*1e-8/(2*abs(wd))
x = wd*(run['t'] - tc)/6.332e-4
print('\n2D Z2d-w1e-9:')
for xx in (2, 3, 4, 5, 6, 6.3):
    k = np.argmin(np.abs(x - xx))
    print(f'   x={xx:+5.1f} Q_in/Qlin={run["Q_in"][k]/Ql:.4f} Ws={run["Ws"][k]:.2e} '
          f'nu_rms={run["nu_rms"][k]:.2e}')

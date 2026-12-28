"""Realised heating and realised shift/linewidth of the heated runs, straight from the tables."""
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an
import prerecomb_estimates as pe

zeta0 = an.sweep_linewidth('Zh')[0]
f_ref = np.mean([an.deposit_fraction(l) for l in ('Zheat-ref', 'Zheat-ref-s1')])
print(f'zeta0 = {zeta0:.4e}, f_ref = {f_ref:.4f}, WINDOW = {pe.WINDOW}')
D_un = None
for label in ('Zheat-C10', 'Zheat-C10-s1', 'Zrel-2', 'Zrel-10', 'Zrel-50', 'Zheat-C3',
              'ZheatL-C30'):
    run = an.load_run(label)
    p = run['pars']
    C, nur, rel = p['heat_capacity'], p['relax_rate'], p.get('rel_shift', 0.0)
    t_win = pe.WINDOW*zeta0/run['wdot']
    D_real = run['Q_cool'][-1]/(C*nur)/t_win
    if label == 'Zheat-C10':
        D_un = D_real
    f = an.deposit_fraction(run)
    x = an.detuning(run)/zeta0
    th = run['theta']
    i_pk = np.argmax(th)
    # where is the deposit made: detuning x at 10, 50, 90% of the final Q_in
    q = run['Q_in']/run['Q_in'][-1]
    xq = [x[np.searchsorted(q, v)] for v in (0.1, 0.5, 0.9)]
    print(f'{label:13s} C={C:<7g} nu_r={nur:g} rel={rel:.4e} | f={f:.4f} f/f_ref={f/f_ref:.3f} '
          f'| D_real={D_real:6.3f} peak theta={th.max():6.2f} at x={x[i_pk]:+.2f} | '
          f'R_param={rel*D_un/zeta0:6.2f} realised shift/zeta0: mean {rel*D_real/zeta0:5.2f}, '
          f'peak {rel*(th.max()-1)/zeta0:5.2f} | x at 10/50/90% of Q_in: '
          + ', '.join(f'{v:+.2f}' for v in xq)
          + f' | t_win*nu_r={t_win*nur:.0f}, nu_r/zeta0={nur/zeta0:.2f}, x range '
          f'{x[0]:+.2f}..{x[-1]:+.2f}')

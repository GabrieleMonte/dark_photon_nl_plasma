"""'Checked and sound' spot checks: count of sweeps, Q_in(end) against trapz(P_in), absorption in
the last tenth of the window, 1D slow sweeps; and the PIC reference oscillator (CPU part)."""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

RC = Path('/tmp/claude-115361/s/359166081400/scratchpad/audit/rc')
rows = list(csv.DictReader(open(RC/'data'/'manifest.csv')))
print('manifest rows', len(rows), ' status ok', sum(r['status'] == 'ok' for r in rows))
sw = [r for r in rows if r['status'] == 'ok' and float(r['wdot']) != 0]
print('sweeps (wdot != 0):', len(sw), ' by model/ndim:',
      {k: sum((r['model'], r['ndim']) == k for r in sw) for k in
       sorted({(r['model'], r['ndim']) for r in sw})})
worst_int, bad_last = 0, []
for r in sw:
    with np.load(RC/'data'/r['file']) as d:
        t, P, Q, W0 = d['t'], d['P_in'], d['Q_in'], d['W0']
    E, wd = float(r['E_DP']), abs(float(r['wdot']))
    Ql = np.pi*E**2/(2*wd)
    tr = np.trapezoid(P, t) + P[0]*t[0]*0.5
    dev = abs(tr/Q[-1] - 1)
    worst_int = max(worst_int, dev)
    last = (Q[-1] - np.interp(t[0] + 0.9*(t[-1] - t[0]), t, Q))/Ql
    if abs(last) > 0.005 or dev > 0.005:
        bad_last.append((r['label'], r['model'], r['ndim'], round(Q[-1]/Ql, 3), round(last, 4),
                         round(dev, 4), round(W0.max()/Ql, 3)))
print(f'worst |trapz(P_in)/Q_in(end) - 1| = {worst_int:.4f}')
print('sweeps with |last-tenth absorption| > 0.5% of Q_lin or integral mismatch > 0.5%:')
for b in bad_last:
    print('   ', b)

# PIC reference oscillator of test_espic_linear.py (CPU)
mu = 1/1836.15267
E_DP, wdot, X = 3e-3, 1e-3, 0.2
Om = np.sqrt(1 + mu)
tc, te = X/wdot, 2*X/wdot


def rhs(t, y):
    E0, ue, ui, Q = y
    Eext = E_DP*np.cos(Om*t + 0.5*wdot*((t - tc)**2 - tc**2))
    return [ue - ui, -(E0 + Eext), mu*(E0 + Eext), 2*Eext*(ui - ue)]


sol = solve_ivp(rhs, (0, te), [0, 0, 0, 0], rtol=1e-10, atol=1e-14, dense_output=True)
ts = np.linspace(te - 2*np.pi, te, 400)
Ql = np.pi*E_DP**2/(2*wdot)
print(f'PIC test reference: exact oscillator Q_in/Q_lin = {sol.sol(ts)[3].mean()/Ql:.4f}; noise '
      f'term {2*np.sqrt(1/(Ql*64*64*1024)):.2%}')

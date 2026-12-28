"""Finding 1: what the acc runs themselves say about the line profile g(x_eff) and its far wing.
g is reconstructed from each run: dQ = P dt, x_eff = (wdot (t - t_cross) + shift)/zeta0."""
from pathlib import Path
import numpy as np

RC = Path('/tmp/claude-115361/s/359166081400/scratchpad/audit/rc')
OUT = RC/'review'/'out'
edges = np.array([-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.5, 9.0])
print('g(x_eff) = 2 zeta0 <P>/E^2 reconstructed in bins of effective detuning; last columns: '
      'deposit/Q_lin at x_eff > 2 and its share of the run deposit')
print(f'{"run":22s}' + ''.join(f'{f"{a:g}..{b:g}":>10s}' for a, b in zip(edges[:-1], edges[1:]))
      + f'{"f(x>2)":>9s}{"share":>7s}')
for path in sorted(OUT.glob('acc_*.npz')):
    with np.load(path) as a:
        R, E = float(a['R']), float(a['E_DP'])
        Ql, z0, wd, tc = float(a['Q_lin']), float(a['zeta0']), float(a['wdot']), float(a['t_cross'])
        rs = float(a['rel_shift'])
        t, Q, th = a['t'], a['Q_in'], a['theta']
    xe = (wd*(t - tc) + (rs*(th - 1) if R > 0 else 0))/z0
    gs = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (xe >= lo) & (xe < hi)
        if m.sum() < 5:
            gs.append(np.nan)
            continue
        i0, i1 = np.flatnonzero(m)[[0, -1]]
        dQ, dt = Q[i1] - Q[i0], t[i1] - t[i0]
        gs.append(2*z0*(dQ/dt)/E**2)
    i2 = np.searchsorted(xe, 2.0)
    fw = (Q[-1] - Q[i2])/Ql
    print(f'{path.stem:22s}' + ''.join(f'{g:10.3f}' for g in gs) + f'{fw:9.4f}{fw*Ql/Q[-1]:7.3f}')

# the scan's hot branch for comparison (E = 1e-4, zeta_ref = 6.9e-4)
d = np.load(RC/'data'/'detune'/'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz',
            allow_pickle=True)
res = dict(d['results'].item())
print('scan hot g:', {x: round(2*6.9e-4*res[('hot', x)]['P']/1e-8, 3)
                      for b, x in sorted(res) if b == 'hot' and -1.5 <= x <= 8})

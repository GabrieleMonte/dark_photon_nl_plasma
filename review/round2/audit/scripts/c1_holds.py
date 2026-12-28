"""Finding 3: the hold and long runs behind f_inf = 0.56 +- 0.06: durations, ignition times,
block means after ignition, and the error budget of the trapezoid."""
from pathlib import Path
import numpy as np

RC = Path('/tmp/claude-115361/s/359166081400/scratchpad/audit/rc')
OUT = RC/'review'/'out'
E, ZR = 1e-4, 6.9e-4
NORM = np.pi*E**2/2

for path in sorted(OUT.glob('rhold_*.npz')) + sorted(OUT.glob('hold_*.npz')) \
        + sorted(OUT.glob('long_*.npz')):
    with np.load(path, allow_pickle=True) as d:
        keys = d.files
        t, P, Ws, W0 = d['t'], d['P_in'], d['Ws'], d['W0']
        meta = {k: (float(d[k]) if d[k].ndim == 0 and d[k].dtype.kind in 'fi' else None)
                for k in keys if d[k].ndim == 0}
    x = meta.get('x_hold', meta.get('x'))
    t_ramp = meta.get('t_ramp') or 0.0
    lit = np.flatnonzero((t > t_ramp) & (Ws > 1e-3))
    t_ign = t[lit[0]] if lit.size else np.nan
    print(f'\n{path.name}: scalars {{' + ', '.join(f'{k}: {v:g}' for k, v in meta.items()
                                                  if v is not None) + '}')
    print(f'   t_end = {t[-1]:.3g}, t_ramp = {t_ramp:.3g}, Ws > 1e-3 first at {t_ign:.3g} '
          f'({(t[-1] - t_ign):.3g} after it to the end), Ws(end) = {Ws[-1]:.2e}, '
          f'W0(end) = {W0[-1]:.3e}, adiabatic W0 = {E**2/(4*(x*ZR)**2):.3e}')
    t0 = t_ramp
    edges = np.linspace(t0, t[-1], 13)
    means = [P[(t > a) & (t <= b)].mean()*1e6 for a, b in zip(edges[:-1], edges[1:])]
    print('   P [1e-6] in 12 blocks after the ramp: ' + ' '.join(f'{m:6.2f}' for m in means))
    ws = [Ws[(t > a) & (t <= b)].mean() for a, b in zip(edges[:-1], edges[1:])]
    print('   Ws        in 12 blocks after the ramp: ' + ' '.join(f'{m:6.0e}' for m in ws))

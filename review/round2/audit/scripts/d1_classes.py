"""Finding 4: blind fits of f against drive, with and without the pump-peak class."""
import csv
from pathlib import Path
import numpy as np

RC = Path('/tmp/claude-115361/s/359166081400/scratchpad/audit/rc')
rows = {r['label']: r for r in csv.DictReader(open(RC/'data'/'manifest.csv'))}
FLUID = ('Zp', 'Zp-s1', 'Zp-s2', 'Z2d-w1e-8', 'Znum-dt2-s0', 'Znum-dt2-s1', 'Znum-dt2-s2',
         'Znum-dx3-s0', 'Znum-dx3-s1', 'Znum-dx3-s2', 'Z2d-w3e-9', 'Z2d-w1e-9', 'ZA40',
         'Zw3e-5-A6', 'Zw3e-5-A6-s1', 'Zw3e-5-A11', 'Zw1e-5-A6', 'Zw3e-6-A6', 'Zw1e-6-A6',
         'Zh', 'Zh-s1', 'Zh-s2', 'Zheat-ref', 'Zheat-ref-s1', 'ZheatL-ref')
data = []
for l in FLUID:
    r = rows[l]
    with np.load(RC/'data'/r['file']) as d:
        E, wd = float(r['E_DP']), float(r['wdot'])
        Ql = np.pi*E**2/(2*wd)
        data.append((l, E, (E/8)**(2/3)/np.sqrt(wd), d['W0'].max()/Ql, d['Q_in'][-1]/Ql,
                     float(r['L']), int(r['seed'])))
for p in sorted((RC/'review'/'out').glob('sweep_start*.npz')):
    with np.load(p) as d:
        E, wd = float(d['E_DP']), float(d['wdot'])
        Ql = np.pi*E**2/(2*wd)
        data.append((p.stem, E, (E/8)**(2/3)/np.sqrt(wd), d['W0'].max()/Ql, d['Q_in'][-1]/Ql,
                     512.0, -1))
lab = [d[0] for d in data]
E, A, pk, f = (np.array([d[i] for d in data]) for i in (1, 2, 3, 4))


def fit(mask, cols, names):
    X = np.column_stack([np.ones(mask.sum())] + [c[mask] for c in cols])
    y = f[mask]
    beta, res, rank, sv = np.linalg.lstsq(X, y, rcond=None)
    dof = mask.sum() - X.shape[1]
    s2 = ((y - X@beta)**2).sum()/max(dof, 1)
    cov = s2*np.linalg.inv(X.T@X)
    return ', '.join(f'{n} = {b:+.4f} +- {np.sqrt(c):.4f}' for n, b, c in
                     zip(['const'] + names, beta, np.diag(cov))) + f'  (n = {mask.sum()}, rms '\
        f'{np.sqrt(s2):.3f})'


lE = np.log10(E)
weak = E <= 1e-4
print('all fluid + test runs, E <= 1e-4:')
print('  f ~ logE            :', fit(weak, [lE], ['df/dlog10E']))
print('  f ~ peak            :', fit(weak, [pk], ['df/dpeak']))
print('  f ~ peak + logE     :', fit(weak, [pk, lE], ['df/dpeak', 'df/dlog10E']))
print('  f ~ log A* + logE   :', fit(weak, [np.log10(A), lE], ['df/dlog10A', 'df/dlog10E']))
stored = weak & np.array([not l.startswith('sweep_start') for l in lab])
print('stored runs only, E <= 1e-4:')
print('  f ~ peak + logE     :', fit(stored, [pk, lE], ['df/dpeak', 'df/dlog10E']))
slow = weak & (pk < 0.03)
print('slow class (peak < 0.03), E <= 1e-4:', [(l, round(float(x), 3)) for l, x in
                                               zip(np.array(lab)[slow], f[slow])])
print('  f ~ logE            :', fit(slow, [lE], ['df/dlog10E']))
b = np.polyfit(lE[slow], np.log(f[slow]), 1)
print(f'  power law exponent p (ln f vs ln E): {b[0]/np.log(10):+.4f}')
for sc in (0.035, 0.07):
    sl = sc/np.sqrt(((lE[slow] - lE[slow].mean())**2).sum())
    print(f'  with a single-run scatter of {sc}: slope error {sl:.4f} per decade -> p error '
          f'{sl/0.57/np.log(10):.4f}')
allslow = pk < 0.03
print('slow class incl. 3e-4:', fit(allslow, [lE], ['df/dlog10E']))
# nominal A* ~ 5-6 series as in notebook 08 (seed means per drive)
ser = {}
for l, e, a, p_, ff in zip(lab, E, A, pk, f):
    if 5.0 <= a <= 6.4 and not l.startswith('sweep_start') and e <= 1e-4:
        ser.setdefault(e, []).append(ff)
es = np.array(sorted(ser))
fm = np.array([np.mean(ser[e]) for e in es])
b = np.polyfit(np.log(es), np.log(fm), 1)
print('A* ~ 5-6 series, seed means:', dict(zip(es, fm.round(3))), f' exponent {b[0]:+.4f}')
# scatter of same-parameter seeds
for grp in (('Zp', 'Zp-s1', 'Zp-s2'), ('Znum-dt2-s0', 'Znum-dt2-s1', 'Znum-dt2-s2'),
            ('Znum-dx3-s0', 'Znum-dx3-s1', 'Znum-dx3-s2'), ('Zh', 'Zh-s1', 'Zh-s2'),
            ('Zheat-ref', 'Zheat-ref-s1')):
    v = np.array([f[lab.index(g)] for g in grp])
    print(f'  seeds {grp[0]}: {v.round(3)} std {v.std(ddof=1):.3f} ({v.std(ddof=1)/v.mean():.1%})')

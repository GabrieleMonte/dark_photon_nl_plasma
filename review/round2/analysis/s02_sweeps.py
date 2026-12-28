"""Independent recomputation of f, |zeta|, A, peak pump, window coverage and terminal slope
for every sweep; also kappa and Q_in/Q_Li. Uses only the tables."""
import numpy as np
from load import manifest, load

rows = manifest()
R = {r['label']: load(r) for r in rows if r['model'] == 'zakharov' or r['label'] in
     ('P1', 'P1-fixed', 'P1-age', 'H3', 'H3-cool')}


def late(run, key, frac=0.5, t_lo=None, t_hi=None):
    t = run['t']
    if t_lo is None:
        t_lo = frac*t[-1]
    if t_hi is None:
        t_hi = t[-1]
    m = (t >= t_lo) & (t <= t_hi)
    return run[key][m].mean()


def zeta_of(label, **kw):
    run = R[label]
    E = float(run['row']['E_DP'])
    return E/(2*np.sqrt(late(run, 'W0', **kw)))


# my own mapping sweep -> fixed run on the same grid/variant (independent of FIXED_OF)
def fixed_for(r):
    lab = r['label']
    if lab.startswith('Z2d-1D') or lab == 'Zrev-1D':
        return 'Z1a-1D'
    if lab.startswith('Z2d-w'):
        return 'Z1a'
    if lab in ('Zp', 'Zp-s1', 'Zp-s2', 'ZA40', 'Zrev-2D') or lab.startswith('Znum'):
        return 'Zlong'
    if lab.startswith('Zw3e-5'):
        return 'Zw3e-5-fixed'
    if lab.startswith('Zs-'):
        return lab + '-fixed'
    if lab == 'Zw1e-5-A6':
        return 'Zw1e-5-fixed'
    if lab == 'Zw3e-6-A6':
        return 'Zw3e-6-fixed'
    if lab in ('Zh', 'Zh-s1', 'Zh-s2', 'Z3d-2d-A4', 'H3', 'H3-cool'):
        return 'Z3d-2d-fixed'
    if lab == 'Zstrong-A6':
        return 'Zstrong-fixed'
    if lab.startswith('Zo-A'):
        return 'Zo-fixed'
    if lab == 'Z3p':
        return 'Z3long'
    if lab == 'P1':
        return 'P1-fixed'
    return None


# 2D power law from the four fixed runs (late halves), for Zw1e-6-A6
fit_labels = ('Z1a', 'Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed')
Es = np.array([float(R[l]['row']['E_DP']) for l in fit_labels])
zs = np.array([zeta_of(l) for l in fit_labels])
c, cov = np.polyfit(np.log(Es), np.log(zs), 1, cov=True)
print('zeta fixed (late half):', dict(zip(fit_labels, zs)))
print(f'p (Z1a + 3) = {c[0]:.4f} +- {np.sqrt(cov[0,0]):.4f}')

out = []
print(f'{"label":16s} {"E":>6s} {"wdot":>9s} {"zeta":>9s} {"A":>5s} {"f":>6s} {"peak":>6s} '
      f'{"x0":>6s} {"x1":>6s} {"f@x1-1":>7s} {"df10%":>7s} {"dfdx_end":>8s} {"bud/Q":>9s} '
      f'{"QinQLi":>6s} {"kappa":>5s}')
for r in rows:
    wd = float(r['wdot'])
    lab = r['label']
    if wd == 0 or lab not in R:
        continue
    if 'heat' in lab or 'coll' in lab or 'rel' in lab:
        fixed = 'Z3d-2d-fixed'
    else:
        fixed = fixed_for(r)
    run = R[lab]
    E = float(r['E_DP'])
    awd = abs(wd)
    Qlin = np.pi*E**2/(2*awd)
    t = run['t']
    f = run['Q_in'][-1]/Qlin
    if lab == 'Zw1e-6-A6':
        zeta = np.exp(c[1])*E**c[0]
        Pss = np.nan
    else:
        if lab == 'P1':
            zeta = zeta_of(fixed, t_lo=1.5e4, t_hi=3e4)
            Pss = late(R[fixed], 'P_in', t_lo=1.5e4, t_hi=3e4)
        else:
            zeta = zeta_of(fixed)
            Pss = late(R[fixed], 'P_in')
    A = zeta/np.sqrt(awd)
    Delta0 = run['pars'].get('Delta0', 0.0)
    det = Delta0 + wd*(t - float(r['t_cross']))
    x = det/zeta
    peak = run['W0'].max()/Qlin
    # deposit one linewidth before the end, gain over last 10% of the run
    i1 = np.searchsorted(np.abs(x - x[0]), abs(x[-1] - x[0]) - 1.0)
    f_before = run['Q_in'][min(i1, t.size - 1)]/Qlin
    i10 = int(0.9*t.size)
    df10 = f - run['Q_in'][i10]/Qlin
    # terminal slope df/dx over the last 10% (per linewidth)
    dfdx = df10/abs(x[-1] - x[i10])
    bud = run['budget_err'][-1]/run['Q_in'][-1]
    QLi = Pss*np.sqrt(1.5/awd)
    ratio = run['Q_in'][-1]/QLi
    kappa = ratio/(A*f)
    out.append((lab, E, wd, zeta, A, f, peak, x[0], x[-1]))
    print(f'{lab:16s} {E:6.0e} {wd:9.2e} {zeta:9.3e} {A:5.1f} {f:6.3f} {peak:6.3f} '
          f'{x[0]:6.2f} {x[-1]:6.2f} {f_before:7.3f} {df10:7.4f} {dfdx:8.4f} {bud:9.1e} '
          f'{ratio:6.1f} {kappa:5.2f}')

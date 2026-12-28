"""Fading exponents, regime numbers (onset ratio, peak pump), f vs peak pump, budgets, seeds,
weak-drive fit under alternative choices."""
import numpy as np
from load import manifest, load, by_label

M = by_label()
rows = manifest()


def get(lab):
    return load(M[lab])


def fade(lab, t1, t2, nb=8):
    run = get(lab)
    t, P = run['t'], run['P_in']
    e = np.logspace(np.log10(t1), np.log10(t2), nb + 1)
    x, y = [], []
    for i in range(nb):
        m = (t >= e[i]) & ((t < e[i+1]) if i < nb - 1 else (t <= e[i+1]*(1 + 1e-12)))
        x.append(np.log(np.sqrt(e[i]*e[i+1])))
        y.append(np.log(P[m].mean()))
    c, cov = np.polyfit(x, y, 1, cov=True)
    return -c[0], np.sqrt(cov[0, 0])


print('--- fading exponents a (P ~ t^-a) ---')
for lab, t1, t2 in (('Zlong', 3e4, 1e7), ('P1-age', 3e4, 1e6), ('Z3long', 3e4, 3e5),
                    ('Zw3e-6-fixed', 3e5, 1.5e6), ('Zlong', 1e5, 1e7), ('Zlong', 1e6, 1e7),
                    ('P1-age', 1e5, 1e6)):
    for nb in (6, 8, 10):
        a, s = fade(lab, t1, t2, nb)
        print(f'  {lab:13s} [{t1:.0e},{t2:.1e}] nb={nb}: a = {a:+.3f} +- {s:.3f}')
# Zlong halves and decades of P and W0
run = get('Zlong')
t = run['t']
for lo, hi in ((3e4, 1e5), (1e5, 1e6), (1e6, 5e6), (5e6, 1e7)):
    m = (t >= lo) & (t <= hi)
    print(f'  Zlong [{lo:.0e},{hi:.0e}]: <P>={run["P_in"][m].mean():.3e} <W0>={run["W0"][m].mean():.3e} '
          f'<Ws>={run["Ws"][m].mean():.3e} nu_rms={run["nu_rms"][m].mean():.3e} '
          f'bud/Q={run["budget_err"][m][-1]/run["Q_in"][m][-1]:.1e}')

print('\n--- budgets: |budget_err|/Q_in at end and max over the second half, Zakharov ---')
vals = []
for r in rows:
    run = load(r)
    Q = run['Q_in']
    h = Q.size//2
    end = abs(run['budget_err'][-1]/Q[-1])
    mx = np.max(np.abs(run['budget_err'][h:]/Q[h:]))
    vals.append((r['label'], r['model'], end, mx))
zak = [v for v in vals if v[1] == 'zakharov']
print('Zakharov: n =', len(zak), ' end: min %.1e max %.1e median %.1e' %
      (min(v[2] for v in zak), max(v[2] for v in zak), np.median([v[2] for v in zak])))
print('  runs with end |bud|/Q > 1e-4:', sum(v[2] > 1e-4 for v in zak), 'of', len(zak))
print('  > 1e-3:', [(v[0], f'{v[2]:.1e}') for v in zak if v[2] > 1e-3])
print('ES PIC:', [(v[0], f'{v[2]:.1e}') for v in vals if v[1] == 'espic'])

print('\n--- regime: peak pump and onset ratios (own first-peak) ---')
FIX = {'Z2d-w': 'Z1a', 'Zw3e-5': 'Zw3e-5-fixed', 'Zw1e-5-A6': 'Zw1e-5-fixed',
       'Zw3e-6-A6': 'Zw3e-6-fixed', 'Z3p': 'Z3long', 'P1': 'P1-fixed'}


def first_peak(lab):
    run = get(lab)
    W0 = run['W0']
    rm = np.maximum.accumulate(W0)
    drop = np.flatnonzero(W0 < 0.5*rm)
    return run['t'][np.argmax(W0[:drop[0] + 1])], W0[:drop[0] + 1].max()


tab = []
for r in rows:
    lab, wd = r['label'], float(r['wdot'])
    if wd <= 0 or r['model'] != 'zakharov' and lab not in ('P1', 'H3', 'H3-cool'):
        continue
    if any(s in lab for s in ('heat', 'coll', 'rel')):
        continue
    if lab.startswith('Z2d-1D'):
        fx = 'Z1a-1D'
    elif lab.startswith('Z2d-w'):
        fx = 'Z1a'
    elif lab in ('Zp', 'Zp-s1', 'Zp-s2', 'ZA40') or lab.startswith('Znum'):
        fx = 'Zlong'
    elif lab.startswith('Zw3e-5'):
        fx = 'Zw3e-5-fixed'
    elif lab.startswith('Zs-'):
        fx = lab + '-fixed'
    elif lab in FIX:
        fx = FIX[lab]
    elif lab in ('Zh', 'Zh-s1', 'Zh-s2', 'Z3d-2d-A4', 'H3', 'H3-cool'):
        fx = 'Z3d-2d-fixed'
    elif lab == 'Zstrong-A6':
        fx = 'Zstrong-fixed'
    elif lab.startswith('Zo-'):
        fx = 'Zo-fixed'
    else:
        fx = None
    run = load(r)
    E = float(r['E_DP'])
    Ql = np.pi*E**2/(2*wd)
    f = run['Q_in'][-1]/Ql
    peak = run['W0'].max()/Ql
    onset = first_peak(fx)[0]*np.sqrt(wd) if fx else np.nan
    # own-run onset: time when nu_rms first exceeds 1e-3, relative to t_cross, in LZ times
    i = np.argmax(run['nu_rms'] > 1e-3) if (run['nu_rms'] > 1e-3).any() else -1
    own = (run['t'][i] - float(r['t_cross']))*np.sqrt(wd) if i >= 0 else np.nan
    tab.append((lab, int(r['ndim']), r['model'], E, wd, f, peak, onset, own, fx))
    print(f'  {lab:14s} {r["ndim"]}D E={E:.0e} f={f:.3f} peak={peak:.3f} '
          f'onset_fixed*sqrt(wd)={onset:5.2f}  own ignition (t_ign-t_cross)*sqrt(wd)={own:+6.2f} '
          f'[{fx}]')

two = [v for v in tab if v[1] >= 2]
bef = [v for v in two if v[6] < 0.25]
aft = [v for v in two if v[6] >= 0.25]
print(f'2D/3D/PIC: before n={len(bef)} peak max {max(v[6] for v in bef):.3f}, f '
      f'{min(v[5] for v in bef):.3f}-{max(v[5] for v in bef):.3f}, onset ratio max '
      f'{np.nanmax([v[7] for v in bef]):.3f}; after n={len(aft)} peak min '
      f'{min(v[6] for v in aft):.3f} f {min(v[5] for v in aft):.3f}-{max(v[5] for v in aft):.3f} '
      f'onset min {np.nanmin([v[7] for v in aft]):.3f}')
print('distinct (fixed run, wdot) pairs in before:', len({(v[9], v[4]) for v in bef}),
      ' after:', len({(v[9], v[4]) for v in aft}))
print('after-class valid-model (E<1e-3) onset ratios:', [(v[0], round(v[7], 2)) for v in aft
                                                          if v[3] < 1e-3])
print('before-class sorted by onset ratio (top 6):',
      sorted([(round(v[7], 3), v[0], round(v[6], 3), round(v[5], 3)) for v in bef
              if np.isfinite(v[7])])[-6:])

# f against peak pump, 2D Zakharov default-parameter collapse-first
d2 = [v for v in bef if v[1] == 2 and v[2] == 'zakharov' and not v[0].startswith('Zs-')]
pk = np.array([v[6] for v in d2])
ff = np.array([v[5] for v in d2])
c = np.polyfit(pk, ff, 1)
print(f'\n2D Zakharov default collapse-first (n={len(d2)}): f = {c[1]:.3f} + {c[0]:.3f} * peak; '
      f'corr = {np.corrcoef(pk, ff)[0,1]:.2f}; rms resid = {np.std(ff - np.polyval(c, pk)):.3f}')
lo = ff[pk < 0.05]
hi = ff[pk > 0.1]
print(f'  peak<0.05: n={lo.size} f = {lo.mean():.3f} +- {lo.std(ddof=1):.3f} (range '
      f'{lo.min():.3f}-{lo.max():.3f}); peak>0.1: n={hi.size} f = {hi.mean():.3f} +- '
      f'{hi.std(ddof=1):.3f} (range {hi.min():.3f}-{hi.max():.3f})')
print('  peak<0.05 runs:', [(v[0], v[3], round(v[5], 3)) for v in d2 if v[6] < 0.05])

# --- weak-drive fit alternatives ---
print('\n--- f vs E_DP fits ---')
E5 = np.array([1e-4, 3e-5, 1e-5, 3e-6, 1e-6])
f5 = np.array([np.mean([0.716, 0.687, 0.632]), np.mean([0.706, 0.698]), 0.644, 0.578, 0.563])
n5 = np.array([3, 2, 1, 1, 1])
sc = 0.063
w = 1/(sc/np.sqrt(n5))
c, cov = np.polyfit(np.log(E5), np.log(f5), 1, w=w, cov='unscaled')
print(f'all five (notebook 08): p = {c[0]:+.3f} +- {np.sqrt(cov[0,0]):.3f}, f(3e-7) = '
      f'{np.exp(np.polyval(c, np.log(3e-7))):.3f}')
c, cov = np.polyfit(np.log(E5[:3]), np.log(f5[:3]), 1, w=w[:3], cov='unscaled')
print(f'three wide-window drives (1e-4..1e-5): p = {c[0]:+.3f} +- {np.sqrt(cov[0,0]):.3f}')
c, cov = np.polyfit(np.log(E5[3:]), np.log(f5[3:]), 1, cov=False), None
print(f'two narrow-window drives (3e-6, 1e-6): p = {c[0]:+.3f}')
# with 9 seeds at 1e-4 (Zp x3 + Znum x6), and seed scatter 11.6% (Zh group) as error scale
f9 = np.mean([0.716, 0.687, 0.632, 0.694, 0.722, 0.652, 0.664, 0.673, 0.619])
for scat in (0.063, 0.116):
    ff5 = f5.copy()
    w2 = 1/(scat/np.sqrt(n5))
    c, cov = np.polyfit(np.log(E5), np.log(ff5), 1, w=w2, cov='unscaled')
    print(f'error scale {scat}: p = {c[0]:+.3f} +- {np.sqrt(cov[0,0]):.3f} '
          f'({c[0]/np.sqrt(cov[0,0]):.1f} sigma)')
# plateau sweeps (peak<0.05) vs drive
pl_ = [(v[3], v[5]) for v in d2 if v[6] < 0.05]
Ep = np.array([a for a, b in pl_])
fp = np.array([b for a, b in pl_])
c, cov = np.polyfit(np.log(Ep), np.log(fp), 1, cov=True)
print(f'plateau sweeps only (peak pump < 0.05, n={Ep.size}, E = {Ep.min():.0e}..{Ep.max():.0e}):'
      f' p = {c[0]:+.4f} +- {np.sqrt(cov[0,0]):.4f}; f(3e-7) = '
      f'{np.exp(np.polyval(c, np.log(3e-7))):.3f}; mean f = {fp.mean():.3f}')

import numpy as np, csv, glob, os
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/'
rows = [r for r in csv.DictReader(open(R + 'manifest.csv')) if r['model'] == 'espic']
for r in rows:
    z = np.load(R + r['file'], allow_pickle=True)
    print('=====', r['label'], r['file'].split('/')[-1])
    print('  keys', z.files)
    if 'header' in z.files:
        print('  header:', str(z['header'])[:300])
    t = z['t']
    E, wd = float(r['E_DP']), float(r['wdot'])
    Qlin = np.pi*E**2/(2*wd) if wd > 0 else np.nan
    print(f'  n={t.size} t0={t[0]:.1f} t1={t[-1]:.1f}  Q_in_end={z["Q_in"][-1]:.4f}  Qlin={Qlin:.4f}  f={z["Q_in"][-1]/Qlin:.4f}')
    for k in ('W0', 'U_grid', 'K_e', 'K_i', 'Q_cool', 'budget_err', 'nu_rms'):
        if k not in z.files:
            continue
        a = z[k]
        print(f'  {k:10s} first {a[0]:.5g} last {a[-1]:.5g} min {a.min():.5g} max {a.max():.5g} mean {a.mean():.5g}')

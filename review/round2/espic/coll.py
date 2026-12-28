import numpy as np, csv
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/'
man = {r['label']: r for r in csv.DictReader(open(R + 'manifest.csv'))}
for lab in ('Zh', 'Zh-s1', 'Zh-s2', 'Zcoll-0.01', 'Zcoll-0.1', 'Zcoll-1', 'Zp', 'Zp-s1', 'Zp-s2'):
    z = np.load(R + man[lab]['file'], allow_pickle=True)
    E, wd = float(man[lab]['E_DP']), float(man[lab]['wdot'])
    Q = z['Q_in'][-1]; Qlin = np.pi*E**2/(2*wd)
    W0 = z['W0']; t = z['t']
    print(f'{lab:12s} f = {Q/Qlin:.4f}  max W0/Qlin {W0.max()/Qlin:.3f}  mean W0 {np.trapezoid(W0, t)/(t[-1]-t[0]):.3e}  nu_rms max {z["nu_rms"].max():.2e}  {man[lab]["variant"]}')

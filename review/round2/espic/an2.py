"""P1-age (thermostatted fixed resonance to 1e6) and P1-fixed: drift of the state."""
import numpy as np, csv
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/'
man = {r['label']: r for r in csv.DictReader(open(R + 'manifest.csv'))}
def load(label):
    z = np.load(R + man[label]['file'], allow_pickle=True)
    d = {k: z[k] for k in z.files if k != 'header'}
    d['E'] = float(man[label]['E_DP']); d['wdot'] = float(man[label]['wdot'])
    return d
r = load('P1-age')
t = r['t']
E = r['E']
edges = [3e4, 1e5, 2e5, 3e5, 4e5, 5e5, 6e5, 7e5, 8e5, 9e5, 1e6]
print('P1-age: window  P(dQ/dt)[1e-6]  <P_in>samp[1e-6]  <W0>[1e-3]  zeta[1e-4]  <U_grid>[1e-3]  K_i   dQcool/dt[1e-6]  heat rate d(budget)/dt [1e-7]')
for lo, hi in zip(edges[:-1], edges[1:]):
    a, b = np.searchsorted(t, lo), min(np.searchsorted(t, hi), t.size - 1)
    dt_ = t[b] - t[a]
    P = (r['Q_in'][b] - r['Q_in'][a])/dt_
    Ps = r['P_in'][a:b].mean()
    W0 = r['W0'][a:b].mean()
    print(f'  {lo:.0e}-{hi:.0e}  {P/1e-6:6.3f}  {Ps/1e-6:6.3f}  {W0/1e-3:6.3f}  {E/(2*np.sqrt(W0))/1e-4:6.3f}  '
          f'{r["U_grid"][a:b].mean()/1e-3:6.3f}  {r["K_i"][a:b].mean():.4f}  '
          f'{(r["Q_cool"][b]-r["Q_cool"][a])/dt_/1e-6:6.3f}  {(r["budget_err"][b]-r["budget_err"][a])/dt_/1e-7:6.3f}')
print('  first 3e4: heat rate', (r['budget_err'][np.searchsorted(t,3e4)] - r['budget_err'][np.searchsorted(t,1e3)])/(2.9e4)/1e-7)
# cumulative cooling factor
print('  cumulative thermostat rescale: exp(-Q_cool/K_e) =', np.exp(-r['Q_cool'][-1]/2.0))
# compare P1-fixed (no thermostat) in the same early window
r2 = load('P1-fixed'); t2 = r2['t']
a, b = np.searchsorted(t2, 1.5e4), t2.size - 1
print(f'P1-fixed 1.5e4-3e4: P = {(r2["Q_in"][b]-r2["Q_in"][a])/(t2[b]-t2[a])/1e-6:.3f}e-6, <W0> = {r2["W0"][a:b].mean():.3e}, '
      f'zeta = {E/(2*np.sqrt(r2["W0"][a:b].mean())):.3e}, U_grid = {r2["U_grid"][a:b].mean():.3e}, K_e end {r2["K_e"][-1]:.3f}')
a, b = np.searchsorted(t, 1.5e4), np.searchsorted(t, 3e4)
print(f'P1-age   1.5e4-3e4: P = {(r["Q_in"][b]-r["Q_in"][a])/(t[b]-t[a])/1e-6:.3f}e-6, <W0> = {r["W0"][a:b].mean():.3e}, '
      f'zeta = {E/(2*np.sqrt(r["W0"][a:b].mean())):.3e}, U_grid = {r["U_grid"][a:b].mean():.3e}')
# Zakharov twins: nu_rms, Ws for comparison
for lab in ('Zlong', 'Zp', 'Zh', 'Z3d-2d-fixed'):
    if lab not in man: 
        print(lab, 'missing'); continue
    z = load(lab)
    n = z['t'].size
    print(f'{lab}: nu_rms mean(late half) {z["nu_rms"][n//2:].mean():.3e} max {z["nu_rms"].max():.3e}; '
          f'Ws mean(late) {z["Ws"][n//2:].mean():.3e} max {z["Ws"].max():.3e}; W0 mean(late) {z["W0"][n//2:].mean():.3e} max {z["W0"].max():.3e}')

"""Table-based checks of the ES PIC runs (read-only on the repository)."""
import numpy as np, csv
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/'
man = {r['label']: r for r in csv.DictReader(open(R + 'manifest.csv')) if r['model'] == 'espic'}
def load(label):
    z = np.load(R + man[label]['file'], allow_pickle=True)
    d = {k: z[k] for k in z.files if k != 'header'}
    d['E'] = float(man[label]['E_DP']); d['wdot'] = float(man[label]['wdot'])
    d['tc'] = float(man[label]['t_cross'])
    return d

GAM = 2.58e-5   # V3 amplitude damping of the uniform mode at ppc 256, dx 1 [omega_pe]

# ---- 1. P1-fixed: stage I, in-situ damping of the linear pump in the production box
r = load('P1-fixed')
t, W0, Q = r['t'], r['W0'], r['Q_in']
E = r['E']
print('P1-fixed stage I: t, W0/(E^2 t^2/4), Q_in/(E^2 t^2/4), U_grid, K_e-2')
n_per = 6
for tt in (200, 500, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 5000, 6000):
    i = np.searchsorted(t, tt)
    sl = slice(i - 3, i + 4)          # ~ one period (rows every 1/omega_pe)
    law = E**2*t[sl]**2/4
    print(f'  {tt:6d}  {np.mean(W0[sl])/np.mean(law):.4f}  {np.mean(Q[sl])/np.mean(law):.4f}  '
          f'{r["U_grid"][i]:.3e}  {r["K_e"][i]-r["K_e"][0]:+.2e}  budget {r["budget_err"][i]:+.2e}')
# fit gamma from Q law: Q = E^2 (1-exp(-g t))^2/(4 g^2) ~ E^2 t^2/4 (1 - g t)
for tt in (1000, 1500, 2000):
    i = np.searchsorted(t, tt); sl = slice(i - 3, i + 4)
    ratio = np.mean(W0[sl])/np.mean(E**2*t[sl]**2/4)
    print(f'   implied gamma from W0 ratio at t={tt}: {(1-ratio)/tt:.2e}')

# ---- 2. sweeps: profile, end slope, collisional share
for lab in ('P1', 'H3', 'H3-cool'):
    r = load(lab)
    t, Q, W0 = r['t'], r['Q_in'], r['W0']
    Qlin = np.pi*r['E']**2/(2*r['wdot'])
    D = r['wdot']*(t - r['tc'])
    print(f'\n{lab}: f = {Q[-1]/Qlin:.4f}, window Delta = {D[0]:.2e} .. {D[-1]:.2e}')
    nb = 20
    edges = np.linspace(0, t.size - 1, nb + 1).astype(int)
    print('   Delta_mid   dQ/Qlin   <W0>      <U_grid>   K_e    K_i   2*gam*W0*dt/dQ')
    for a, b in zip(edges[:-1], edges[1:]):
        dQ = Q[b] - Q[a]
        dtw = t[b] - t[a]
        coll = 2*GAM*np.mean(W0[a:b])*dtw
        print(f'   {0.5*(D[a]+D[b]):+.2e}  {dQ/Qlin:+.4f}  {np.mean(W0[a:b]):.3e}  '
              f'{np.mean(r["U_grid"][a:b]):.3e}  {r["K_e"][b]:.3f}  {r["K_i"][b]:.4f}  {coll/dQ if dQ else np.nan:+.3f}')
    dtrow = np.diff(t)
    coll_tot = 2*GAM*np.sum(0.5*(W0[1:] + W0[:-1])*dtrow)
    print(f'   collisional (V3 gamma) share of Q_in: {coll_tot:.4f} W_* = {coll_tot/Q[-1]:.1%} of Q_in '
          f'(x2 if driven damping is 2 gamma: {2*coll_tot/Q[-1]:.1%})')
    print(f'   numerical heating budget_err(end) = {r["budget_err"][-1]:.4f} = {r["budget_err"][-1]/Q[-1]:.1%} Q_in')
    # last 5% slope
    k = int(0.95*t.size)
    print(f'   deposit in last 5% of window: {(Q[-1]-Q[k])/Qlin:.4f} Q_lin; last 10%: {(Q[-1]-Q[int(0.9*t.size)])/Qlin:.4f}')

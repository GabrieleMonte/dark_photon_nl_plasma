"""Window effects: f at common detuning cuts for the A~6 sweeps; terminal absorption of the
weak-drive and 1D sweeps; ZA40 binned P(Delta) against the scan's hot/cold branches."""
import numpy as np
from load import by_label, load, DATA

M = by_label()


def get(lab):
    return load(M[lab])


def qlin(r):
    return np.pi*float(r['E_DP'])**2/(2*abs(float(r['wdot'])))


ZETA = {'Zp': 4.937e-4, 'Zp-s1': 4.937e-4, 'Zp-s2': 4.937e-4, 'Z2d-w1e-8': 6.332e-4,
        'Zw3e-5-A6': 2.639e-4, 'Zw3e-5-A6-s1': 2.639e-4, 'Zw1e-5-A6': 1.252e-4,
        'Zw3e-6-A6': 5.212e-5, 'Zw1e-6-A6': 2.405e-5, 'Zh': 1.264e-3, 'Zh-s1': 1.264e-3,
        'Zh-s2': 1.264e-3, 'Zw3e-5-A11': 2.639e-4, 'Z2d-w3e-9': 6.332e-4, 'Z2d-w1e-9': 6.332e-4,
        'ZA40': 4.937e-4}

print('f(x) = Q_in/Q_lin at Delta = x |zeta| (linear interp.), and Q in windows')
print(f'{"run":14s} {"x0":>6s} {"x_end":>6s} ' + ' '.join(f'{x:>6.1f}' for x in
      (-1.5, -1, -0.5, 0, 1, 2, 3, 4, 6)) + '   f_end  f(3)-f(-1.5)')
for lab, z in ZETA.items():
    run = get(lab)
    r = M[lab]
    wd, tc = float(r['wdot']), float(r['t_cross'])
    x = wd*(run['t'] - tc)/z
    fx = run['Q_in']/qlin(r)
    vals = [np.interp(xx, x, fx) if x[0] <= xx <= x[-1] else np.nan for xx in
            (-1.5, -1, -0.5, 0, 1, 2, 3, 4, 6)]
    f3 = np.interp(min(3.0, x[-1]), x, fx) - np.interp(max(-1.5, x[0]), x, fx)
    print(f'{lab:14s} {x[0]:6.2f} {x[-1]:6.2f} ' + ' '.join(f'{v:6.3f}' for v in vals)
          + f'  {fx[-1]:6.3f}  {f3:6.3f}')

print()
print('Terminal absorption: mean P_in over the last 5% and 10% of the run, in units of the')
print('run-averaged deposit rate f*Q_lin/T, and as df per unit |zeta|')
for lab in ('Zw3e-6-A6', 'Zw1e-6-A6', 'Zw1e-5-A6', 'Zw3e-5-A6', 'Zp', 'ZA40',
            'Z2d-1D-w1e-8', 'Z2d-1D-w3e-9', 'Z2d-1D-w1e-9', 'Zrev-1D', 'H3-cool', 'H3', 'P1'):
    run = get(lab)
    r = M[lab]
    t = run['t']
    Q = run['Q_in']/qlin(r)
    n = t.size
    parts = []
    for a, b in ((0.5, 0.6), (0.6, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 1.0)):
        parts.append(Q[int(b*n) - 1] - Q[int(a*n)])
    print(f'{lab:14s} f={Q[-1]:.3f}; gain per 10% of run from 50%: '
          + ', '.join(f'{p:+.4f}' for p in parts))

# ---------------- ZA40 against the scan ----------------
print()
run = get('ZA40')
r = M['ZA40']
zref = 6.9e-4
wd, tc = float(r['wdot']), float(r['t_cross'])
D = wd*(run['t'] - tc)
x = D/zref
d = np.load(DATA / 'detune' / 'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz',
            allow_pickle=True)
res = dict(d['results'].item())
edges = np.arange(-2.25, 3.26, 0.5)
print('ZA40 binned P_in [1e-6] in bins of 0.5 zeta_ref centred on the scan points; block err '
      '(6 blocks); scan hot, cold; nu_rms mean in bin; W0 mean in bin')
norm = np.pi*1e-8/2
tot = 0
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (x >= lo) & (x < hi)
    P = run['P_in'][m]
    b = np.array([c.mean() for c in np.array_split(P, 6)])
    xc = 0.5*(lo + hi)
    h = res.get(('hot', xc), {}).get('P', np.nan)
    he = res.get(('hot', xc), {}).get('P_err', np.nan)
    c = res.get(('cold', xc), {}).get('P', np.nan)
    tot += P.mean()*(hi - lo)*zref/norm
    print(f'  x={xc:+5.2f}: ZA40 {P.mean()/1e-6:7.3f} +- {b.std(ddof=1)/np.sqrt(6)/1e-6:5.3f} | '
          f'hot {h/1e-6:7.3f} +- {he/1e-6:5.3f} | cold {c/1e-6:7.3f} | nu_rms '
          f'{run["nu_rms"][m].mean():.2e} W0 {run["W0"][m].mean():.2e} | cum f {tot:.3f}')

# where does ZA40 ignite: first time nu_rms > 1e-3, and Q_in reaches 1% of final
i = np.argmax(run['nu_rms'] > 1e-3)
j = np.argmax(run['Q_in'] > 0.01*run['Q_in'][-1])
print(f'ZA40: nu_rms first > 1e-3 at Delta = {D[i]:.3e} = {D[i]/zref:+.2f} zeta_ref = '
      f'{D[i]/4.937e-4:+.2f} zeta(Zlong); Q reaches 1% of final at Delta = {D[j]:.3e} = '
      f'{D[j]/zref:+.2f} zeta_ref')
print('ZA40 start/end detuning in zeta_ref:', x[0], x[-1])
# adiabatic pump before ignition: W0 vs E^2/(4 Delta^2)
for xx in (-2, -1.5, -1, -0.75):
    k = np.argmin(np.abs(x - xx))
    print(f'  x={xx}: W0={run["W0"][k]:.3e}, adiabatic E^2/(4 D^2)={1e-8/(4*D[k]**2):.3e}, '
          f'nu_rms={run["nu_rms"][k]:.2e}')

# same for the other slow sweeps: ignition detuning in units of each one's zeta
print()
for lab in ('Z2d-w1e-8', 'Z2d-w3e-9', 'Z2d-w1e-9', 'Zp', 'ZA40', 'Zw3e-5-A6', 'Zw3e-5-A11',
            'Zw1e-5-A6', 'Zw3e-6-A6', 'Zw1e-6-A6', 'Zh', 'Zrev-2D'):
    run = get(lab)
    r = M[lab]
    wd, tc = float(r['wdot']), float(r['t_cross'])
    D = wd*(run['t'] - tc)
    z = ZETA.get(lab, 4.937e-4)
    i = np.argmax(run['nu_rms'] > 1e-3)
    j = np.argmax(run['Q_in'] > 0.02*run['Q_in'][-1])
    print(f'{lab:12s}: nu_rms>1e-3 first at x = {D[i]/z:+.2f} |zeta| (t = {run["t"][i]:.3g}); '
          f'Q reaches 2% at x = {D[j]/z:+.2f}; start x0 = {D[0]/z:+.2f}')

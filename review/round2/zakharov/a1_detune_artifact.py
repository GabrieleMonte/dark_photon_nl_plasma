"""
A1: are the un-ignited cold-branch points of the detuning scans the undamped linear beat?
For a cold linear plasma at fixed detuning Delta, P_in(t) = (E^2/(2 Delta)) sin(Delta t), and
the late-half mean over [T/2, T] is -(E^2/(2 Delta^2)) (cos(Delta T) - cos(Delta T/2))/(T/2).
"""
import sys
import numpy as np
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an

E = 1e-4
norm = np.pi*E**2/2
for nd, fn, T in ((2, 'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz', 3e4),
                  (3, 'detune_zak3d_Edp1e-04_N256_L512_nus0.5_seed1.npz', 3e4)):
    d = np.load('/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/detune/' + fn,
                allow_pickle=True)
    res = dict(d['results'].item())
    z = float(d['zeta_ref']) if 'zeta_ref' in d.files else 6.9e-4
    print(f'--- {nd}D, zeta_ref = {z:.4e}')
    beat = {}
    for key in sorted((k for k in res if k[0] == 'cold'), key=lambda k: k[1]):
        x = key[1]
        s = res[key]
        if x == 0:
            continue
        D = x*z
        # the diagnostics are sampled every 10 steps; late half = t >= T/2
        t = np.arange(10.0 if nd == 2 else 20.0, T + 1, 10.0 if nd == 2 else 20.0)
        P = E**2/(2*D)*np.sin(D*t)
        P_beat = P[t >= 0.5*t[-1]].mean()
        W0_beat = (E**2/D**2*np.sin(D*t/2)**2)[t >= 0.5*t[-1]].mean()
        beat[x] = P_beat
        print(f'  cold x = {x:+5.2f}: stored P = {s["P"]:+.4e}, linear beat = {P_beat:+.4e}, '
              f'W0 stored = {s["W0"]:.4e}, beat = {W0_beat:.4e}, nu_max = {s["nu_max"]:.2e}')

    # f_inf with un-ignited cold points (nu_max < 1e-3) set to zero
    scan = an.detune_profile(nd)
    sw = scan['sweep']
    f0 = np.sum(sw['weight']*sw['P'])/norm
    P_fix = sw['P'].copy()
    for i, (x, b) in enumerate(zip(sw['x'], sw['branch'])):
        if b == 'cold' and res[('cold', float(x) if float(x) != int(x) else int(x))]['nu_max'] < 1e-3:
            P_fix[i] = 0.0
    f1 = np.sum(sw['weight']*P_fix)/norm
    hot_part = np.sum((sw['weight']*sw['P'])[sw['branch'] == 'hot'])/norm
    cold_part = np.sum((sw['weight']*sw['P'])[sw['branch'] == 'cold'])/norm
    cold_fix = np.sum((sw['weight']*P_fix)[sw['branch'] == 'cold'])/norm
    print(f'  sweep-like f_inf: as stored {f0:.3f} (hot points {hot_part:.3f}, cold points '
          f'{cold_part:.3f}); un-ignited cold points -> 0: {f1:.3f} (cold {cold_fix:.3f}); '
          f'quoted error {an.f_infinity(nd, "sweep")[1]:.3f}')

# ignition points of the 2D cold profile, as analysis.ignition_point, with and without the beat
scan = an.detune_profile(2)
cold = scan['cold']
print('2D cold profile:', dict(zip(cold['x'], np.round(cold['P']/1e-6, 3))))
ign = an.ignition_prediction(2)
print('as in the notebook:', {k: round(v, 3) for k, v in ign.items()})
d = np.load('/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/detune/'
            'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz', allow_pickle=True)
res = dict(d['results'].item())
cold2 = {k: v.copy() if hasattr(v, 'copy') else v for k, v in cold.items()}
for i, x in enumerate(cold['x']):
    key = ('cold', float(x) if float(x) != int(x) else int(x))
    if res[key]['nu_max'] < 1e-3:
        cold2['P'][i] = 0.0
on_f = an.ignition_point(cold2, -1)
on_r = an.ignition_point(cold2, +1)
q = ign['q']
xc = ign['centre']
print(f'un-ignited cold points -> 0: ignition from below {on_f:+.3f}, from above {on_r:+.3f}; '
      f'f_forward = {an.closure_deposit(q, on_f - xc):.3f}, '
      f'f_reversed = {an.closure_deposit(q, -(on_r - xc)):.3f}')
# and with the +0.5 point (ignited only at the very end) also treated as not ignited
cold3 = {k: v.copy() if hasattr(v, 'copy') else v for k, v in cold2.items()}
cold3['P'][np.isclose(cold3['x'], 0.5)] = 0.0
on_r3 = an.ignition_point(cold3, +1)
print(f'also +0.5 -> 0: ignition from above {on_r3:+.3f}, f_reversed = '
      f'{an.closure_deposit(q, -(on_r3 - xc)):.3f}')

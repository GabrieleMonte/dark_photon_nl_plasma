"""Detuning scans: recompute f_inf (2D, 3D) from the stored per-point stats, list trends,
and check the cold branch symmetry and whether points are stationary (coarse series)."""
import numpy as np
from load import DATA

E = 1e-4
norm = np.pi*E**2/2
FILES = {2: 'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz',
         3: 'detune_zak3d_Edp1e-04_N256_L512_nus0.5_seed1.npz'}


def trap_weights(D):
    w = np.zeros_like(D)
    w[:-1] += np.diff(D)/2
    w[1:] += np.diff(D)/2
    return w


for nd, fn in FILES.items():
    d = np.load(DATA / 'detune' / fn, allow_pickle=True)
    res = dict(d['results'].item())
    zref = float(d['zeta_ref']) if 'zeta_ref' in d.files else 6.9e-4
    print(f'\n=== {nd}D scan: files keys {d.files}, zeta_ref = {zref:.4e}, points = {len(res)}')
    k0 = next(iter(res))
    print('stat keys:', list(res[k0].keys()), 'series len', len(res[k0]['series_t']),
          'series t range', res[k0]['series_t'][0], res[k0]['series_t'][-1])
    for br in ('hot', 'cold'):
        keys = sorted([k for k in res if k[0] == br], key=lambda k: k[1])
        print(f'-- {br}: x, P[1e-6], P_err, trend, W0, nu_max | series: mean 1st-half-of-late, '
              f'2nd-half-of-late, n_late')
        for k in keys:
            s = res[k]
            st, sp = np.asarray(s['series_t']), np.asarray(s['series_P'])
            late = st >= 0.5*st[-1]
            h = late.sum()//2
            a, b = sp[late][:h].mean(), sp[late][h:].mean()
            print(f'   {k[1]:+5.2f} {s["P"]/1e-6:8.3f} {s["P_err"]/1e-6:7.3f} {s["trend"]:8.2f} '
                  f'{s["W0"]:.3e} {s["nu_max"]:.4f} | {a/1e-6:8.3f} {b/1e-6:8.3f} {late.sum()}')

    def prof(keys):
        keys = sorted(keys, key=lambda k: k[1])
        x = np.array([k[1] for k in keys], float)
        P = np.array([res[k]['P'] for k in keys])
        Pe = np.array([res[k]['P_err'] for k in keys])
        w = trap_weights(x*zref)
        return x, P, Pe, w

    hot = [k for k in res if k[0] == 'hot']
    cold = [k for k in res if k[0] == 'cold']
    combos = {'sweep': [k for k in cold if k[1] < 0] + [k for k in hot if k[1] >= 0],
              'hot': hot, 'cold': cold,
              'reversed': [k for k in hot if k[1] <= 0] + [k for k in cold if k[1] > 0]}
    for name, keys in combos.items():
        if len(keys) < 2:
            continue
        x, P, Pe, w = prof(keys)
        f = np.sum(w*P)/norm
        fe = np.sqrt(np.sum((w*Pe)**2))/norm
        # contributions
        contrib = w*P/norm
        print(f'f_inf[{name}] = {f:.3f} +- {fe:.3f}; per-point contributions: '
              + ', '.join(f'{xx:+g}:{c:.3f}' for xx, c in zip(x, contrib) if abs(c) > 0.004))
    # sweep-like variants: drop the negative P values, restrict to |x| <= 2, hot-only for x>=-1
    x, P, Pe, w = prof(combos['sweep'])
    print('sweep-like with P clipped >= 0:', np.sum(w*np.clip(P, 0, None))/norm)
    m = np.abs(x) <= 2
    xs_, Ps_, Pes_ = x[m], P[m], Pe[m]
    w2 = trap_weights(xs_*zref)
    print('sweep-like over |x|<=2 only:', np.sum(w2*Ps_)/norm, '+-',
          np.sqrt(np.sum((w2*Pes_)**2))/norm)
    if nd == 2:
        # cold symmetric?
        for xx in (0.5, 1, 1.5, 2, 3, 4, 6):
            a, b = res[('cold', xx)], res[('cold', -xx)]
            print(f'cold +-{xx}: P {a["P"]:.6e} {b["P"]:.6e} identical series: '
                  f'{np.allclose(a["series_P"], b["series_P"], rtol=1e-6, atol=0)} '
                  f'nu_max {a["nu_max"]:.2e} {b["nu_max"]:.2e}')

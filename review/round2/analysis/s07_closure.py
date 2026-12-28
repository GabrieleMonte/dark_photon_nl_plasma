"""Own implementation of the closure-line deposit and the ignition prediction; sensitivity to
the inputs and Monte Carlo over the scan errors."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from load import DATA


def gam(x, q):
    return brentq(lambda g: g*(g*g + x*x)**q - 1.0, 0.0, 1.0 + 1e-12, xtol=1e-15)


def dep(q, x_on):
    tot = 0.0
    for lo, hi in ((-np.inf, -1), (-1, 0), (0, 1), (1, np.inf)):
        lo = max(lo, x_on)
        if hi <= lo:
            continue
        v, _ = quad(lambda x: gam(x, q)/(gam(x, q)**2 + x*x), lo, hi, limit=200)
        tot += v
    return tot/np.pi


p = 0.7091
q = p/(2*(1 - p))
print('q =', q, ' f(-inf) =', dep(q, -np.inf), ' 1-p/2 =', 1 - p/2, ' f(0) =', dep(q, 0.0))

d = np.load(DATA / 'detune' / 'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz',
            allow_pickle=True)
res = dict(d['results'].item())
xs = np.array(sorted(k[1] for k in res if k[0] == 'hot'))
Ph = np.array([res[('hot', x)]['P'] for x in xs])
Phe = np.array([res[('hot', x)]['P_err'] for x in xs])
Pc = np.array([res[('cold', x)]['P'] for x in xs])
Pce = np.array([res[('cold', x)]['P_err'] for x in xs])


def vertex(x, P):
    i = int(np.argmax(P))
    c2, c1, _ = np.polyfit(x[i-1:i+2], P[i-1:i+2], 2)
    return -c1/(2*c2)


def ign(x, P, side, frac=0.5):
    order = np.argsort(side*x)[::-1]
    X, Y = x[order], P[order]
    thr = frac*Y.max()
    j = np.flatnonzero(Y >= thr)[0]
    if j == 0:
        return np.nan
    return X[j-1] + (thr - Y[j-1])*(X[j] - X[j-1])/(Y[j] - Y[j-1])


xc = vertex(xs, Ph)
onf, onr = ign(xs, Pc, -1), ign(xs, Pc, +1)
print(f'centre {xc:.3f}, on_fwd {onf:.3f}, on_rev {onr:.3f} -> f_fwd {dep(q, onf-xc):.3f}, '
      f'f_rev {dep(q, -(onr-xc)):.3f}')

print('\n--- f(x_on) table (closure line, q of p=0.709) ---')
for x in (-3, -2, -1.5, -1.09, -1.0, -0.75, -0.54, -0.5, -0.25, 0, 0.06, 0.2, 0.25, 0.5):
    print(f'  x_on = {x:+.2f}: f_fwd = {dep(q, x):.3f}   (as reversed x\'_on: f_rev = '
          f'{dep(q, -x):.3f})')

print('\n--- sensitivity to p (ignition inputs fixed) ---')
for pp in (0.571, 0.645, 0.667, 0.709, 0.75, 0.8):
    qq = pp/(2*(1 - pp))
    print(f'  p={pp}: 1-p/2={1-pp/2:.3f}  f_fwd={dep(qq, onf-xc):.3f}  f_rev={dep(qq, -(onr-xc)):.3f}')

print('\n--- physically read ignition from nu_max of the cold scan ---')
print('cold nu_max by x:', {x: float(f'{res[("cold", x)]["nu_max"]:.2e}') for x in xs})
print('forward: not ignited at -0.5, ignited at 0 -> on_fwd in (-0.5, 0]: f_fwd in '
      f'[{dep(q, 0-xc):.3f}, {dep(q, -0.5-xc):.3f}]')
print('reversed: ignited at +0.5, not at +1 -> on_rev in [0.5, 1): f_rev in '
      f'[{dep(q, -(0.5-xc)):.3f}, {dep(q, -(1.0-xc)):.3f}]')
print('with ignition detunings measured in the sweeps themselves (nu_rms > 1e-3):')
print(f'  ZA40 (A=35): on_fwd = -0.56 zeta_ref -> f_fwd = {dep(q, -0.56-xc):.3f} (meas 0.573)')
print(f'  Zp (A=4.9): on_fwd = -0.02 zeta_ref -> f_fwd = {dep(q, -0.02-xc):.3f} (meas 0.678)')
print(f'  Zrev-2D (A=4.9): on_rev = +0.34 zeta_ref -> f_rev = {dep(q, -(0.34-xc)):.3f} (meas 0.337)')

# Monte Carlo over the block errors of the scan points
rng = np.random.default_rng(1)
F, Rv, C, On, Onr = [], [], [], [], []
for _ in range(3000):
    ph = Ph + Phe*rng.standard_normal(xs.size)
    pc = Pc + Pce*rng.standard_normal(xs.size)
    # cold branch is symmetric for |x| >= 1 (identical runs): tie the +-x draws
    for x in (1, 1.5, 2, 3, 4, 6):
        pc[xs == x] = pc[xs == -x]
    try:
        c = vertex(xs, ph)
        a, b = ign(xs, pc, -1), ign(xs, pc, +1)
        if not (np.isfinite(a) and np.isfinite(b) and np.isfinite(c)):
            continue
        F.append(dep(q, a - c))
        Rv.append(dep(q, -(b - c)))
        C.append(c)
        On.append(a)
        Onr.append(b)
    except Exception:
        continue
F, Rv = np.array(F), np.array(Rv)
print(f'\nMC over scan block errors (n={F.size}): centre {np.mean(C):.2f}+-{np.std(C):.2f}, '
      f'on_fwd {np.mean(On):.2f}+-{np.std(On):.2f}, on_rev {np.mean(Onr):.2f}+-{np.std(Onr):.2f}')
print(f'  f_fwd = {F.mean():.3f} +- {F.std():.3f}  (16-84%: {np.percentile(F,16):.3f}-'
      f'{np.percentile(F,84):.3f})')
print(f'  f_rev = {Rv.mean():.3f} +- {Rv.std():.3f}  (16-84%: {np.percentile(Rv,16):.3f}-'
      f'{np.percentile(Rv,84):.3f})')

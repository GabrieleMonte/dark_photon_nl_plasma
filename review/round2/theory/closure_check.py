"""
Independent check of the mean-field closure deposit, f = (1 + q)/(1 + 2q) = 1 - p/2, of the
'frequency shift leaves f unchanged' statement, and of the sensitivity of the ignition
predictions (0.59, 0.34) to their measured inputs. Reads the repository's detuning scan
read-only.
"""
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an

beta2 = 4.0                   # 1 + 3 T_i/T_e, fluid ions
E_DP = 1e-4                   # drive of the scans
L_box = 512.0                 # scan box [lambda_De]


# ---------------------------------------------------------------------------
#  Closure line: gamma (gamma^2 + x^2)^q = 1
# ---------------------------------------------------------------------------
def gamma_of(x, q):
    if q == 0:
        return 1.0
    return brentq(lambda g: g*(g*g + x*x)**q - 1.0, 0.0, 1.0 + 1e-12, xtol=1e-15)


def f_closure(q, x_on=-np.inf, shift=None):
    """(1/pi) int gamma/(gamma^2 + x_eff^2) dDelta from x_on; with shift(W0/W0max) the detuning
    is Delta = x_eff - shift, integrated over x_eff with the Jacobian (single-valued case)."""
    def integrand(x):
        g = gamma_of(x, q)
        return g/(g*g + x*x)

    total = 0.0
    for lo, hi in ((-np.inf, -1.0), (-1.0, 0.0), (0.0, 1.0), (1.0, np.inf)):
        lo = max(lo, x_on)
        if hi > lo:
            total += quad(integrand, lo, hi, limit=400, epsabs=1e-13, epsrel=1e-11)[0]
    return total/np.pi


print('--- f = (1+q)/(1+2q) by quadrature ---')
for D in (1, 2, 3):
    q = 2.0/D
    print(f'D={D}: q={q:.3f} quad={f_closure(q):.6f} (2+D)/(4+D)={(2 + D)/(4 + D):.6f}')
for p in (0.0, 4/7, 2/3, 0.69, 0.709, 0.72, 0.9):
    q = p/(2*(1 - p))
    print(f'p={p:.3f}: q={q:.3f} quad={f_closure(q):.6f} 1-p/2={1 - p/2:.6f}')

# ---------------------------------------------------------------------------
#  Shift: brute-force integral over the true detuning with delta_omega = s (W0/W0max)^r
# ---------------------------------------------------------------------------
print('--- frequency shift: brute-force int P dDelta along the stationary curve ---')
q = 0.709/(2*(1 - 0.709))
xe = np.linspace(-400, 400, 3200001)
g = np.array([gamma_of(x, q) for x in xe[::200]])
g = np.interp(xe, xe[::200], g)
w0 = 1.0/(g*g + xe*xe)                       # W0/W0max
for s, r in ((0.0, 1.0), (0.6, 1.0), (1.0, 1.0), (1.0, q), (3.0, 1.0), (14.0, 1.0)):
    Delta = xe + s*w0**r                     # Delta = x_eff - delta_omega, delta_omega = -s w0^r
    P = g/(g*g + xe*xe)
    mono = np.all(np.diff(Delta) > 0)
    f_all = np.trapezoid(P, Delta)/np.pi     # integral with the Jacobian (all branches, signed)
    # a sweep in increasing Delta on a folded curve: follow the lower branch, jump at the fold
    if mono:
        f_fwd = f_rev = f_all
    else:
        d = np.diff(Delta)
        i_up = np.flatnonzero(d < 0)[0]       # first fold met going up in x_eff
        j_up = i_up + np.flatnonzero(Delta[i_up:] > Delta[i_up])[0]
        f_fwd = (np.trapezoid(P[:i_up + 1], Delta[:i_up + 1])
                 + np.trapezoid(P[j_up:], Delta[j_up:]))/np.pi
        i_dn = np.flatnonzero(d < 0)[-1] + 1  # first fold met coming down
        j_dn = np.flatnonzero(Delta[:i_dn] < Delta[i_dn])[-1]
        f_rev = (np.trapezoid(P[i_dn:], Delta[i_dn:])
                 + np.trapezoid(P[:j_dn + 1], Delta[:j_dn + 1]))/np.pi
    print(f'shift/gamma0={s:5.1f} r={r:.2f}: single-valued={mono}  f(Jacobian)={f_all:.4f}  '
          f'f(increasing Delta)={f_fwd:.4f}  f(decreasing Delta)={f_rev:.4f}')

# ---------------------------------------------------------------------------
#  The repository's ignition prediction and its inputs
# ---------------------------------------------------------------------------
print('--- repository ignition prediction ---')
pred = an.ignition_prediction(2)
print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in pred.items()})
scan = an.detune_profile(2)
for name in ('cold', 'hot'):
    b = scan[name]
    print(name, 'x    :', np.array2string(b['x'], precision=2))
    print(name, 'P/Pk :', np.array2string(b['P']/scan['P_linear_peak'], precision=3))
    print(name, 'trend:', np.array2string(b['trend'], precision=2))
for prof in ('sweep', 'hot', 'cold', 'reversed'):
    print('f_inf', prof, an.f_infinity(2, prof))
print('f_inf 3D sweep', an.f_infinity(3, 'sweep'))

qfit = pred['q']
print('--- sensitivity of the two predictions ---')
for frac in (0.1, 0.25, 0.5, 0.75):
    for centre in ('vertex', 'peak', 'moment'):
        for width in ('zeta_ref', 'peak'):
            try:
                pr = an.ignition_prediction(2, frac=frac, centre=centre, width=width)
                print(f'frac={frac} centre={centre:7s} width={width:8s} x_c={pr["centre"]:+.2f} '
                      f'w={pr["width"]:.2f} on={pr["on_forward"]:+.2f}/{pr["on_reversed"]:+.2f} '
                      f'f_fwd={pr["f_forward"]:.3f} f_rev={pr["f_reversed"]:.3f}')
            except Exception as err:
                print(frac, centre, width, 'ERR', err)

# ---------------------------------------------------------------------------
#  Oscillating two-stream threshold of the quiet pump (Zakharov, static ions)
# ---------------------------------------------------------------------------
print('--- OTSI threshold of the quiet pump ---')
zeta_ref = scan['zeta_ref']
D_inf = (E_DP**2/(16*beta2))**(1/3)
k1 = 2*np.pi/L_box
D_box = brentq(lambda D: E_DP**2/(4*D*D) - 4*beta2*(D + 1.5*k1*k1), 1e-6, 1e-2)
print(f'threshold |Delta_on|: infinite box {D_inf:.3e} = {D_inf/zeta_ref:.2f} zeta_ref; '
      f'L=512 box {D_box:.3e} = {D_box/zeta_ref:.2f} zeta_ref')
for x_on in (-0.55, -D_box/zeta_ref, -D_inf/zeta_ref):
    xo = x_on - pred['centre']
    print(f'  Delta_on={x_on:+.2f} zeta -> x_on={xo:+.2f} f_fwd={f_closure(qfit, xo):.3f}')
print(f'reversed, ignition far out (A -> inf, undamped k < k_c): f = {f_closure(qfit):.3f}')

# e-folds a quiet pump above resonance accumulates in a reversed sweep, gamma = W0/(8 beta2)
for wdot, tag in ((1e-8, 'Zrev-2D, A~7'), (1.1e-18*1.0, 'cosmological rate (per omega_p^2)')):
    for x1 in (2.0, 1.0, 0.6):
        n_e = E_DP**2/(32*beta2*wdot*x1*zeta_ref)
        print(f'  {tag}: amplitude e-folds accumulated down to +{x1} zeta: {n_e:.3g}')
print(f'scan: growth rate at +1 zeta = {E_DP**2/(32*beta2*zeta_ref**2):.2e}, '
      f'e-folds in T_RUN=3e4: {3e4*E_DP**2/(32*beta2*zeta_ref**2):.1f}; needed from Ws0=1e-12: '
      f'~{0.5*np.log(1e-2/(1e-12/5000)):.0f}')

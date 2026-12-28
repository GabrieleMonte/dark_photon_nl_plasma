"""
The slow-sweep limit f_inf from the states a slow sweep actually meets (finding 3).

The stored limit integrates the cold branch of the detuning scan below the resonance and the
hot branch above it. The cold branch is a sudden switch-on: its quiet points are a linear beat
(check_detuning_scan.py) and its ignition is set by the doubled pump. Here the approach side
is rebuilt from the ramp-and-hold runs (run_ramp_hold.py), where the drive arrives
adiabatically:

  Delta < -Delta_ign          quiet, no absorption (linear theory and the holds agree);
  -Delta_ign < Delta < 0      late-half power of the holds;
  Delta >= 0                  hot branch of the scan, with the three long runs
                              (run_offresonance_long.py, +0.5 and +1.0; Zlong at 0).

Workflow:
  1. Collect the holds; classify each as quiet or ignited from its sideband energy.
  2. Build the profile and integrate, f_inf = trapz(P, Delta)/(pi E_DP^2/2), for the ignition
     threshold of the box (L = 512) and of an infinite plasma.
  3. Compare with the stored limit, its beat-free variants and the slowest sweeps.

Units: Delta, zeta [omega_p], P [omega_p W_*]. Run from the repository root:
python review/check_slow_sweep_limit.py
"""

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

import analysis as an


# ---- configuration --------------------------------------------------
OUT = ROOT / 'review' / 'out'
E_DP = 1e-4
ZETA_REF = 6.9e-4                                 # scan reference |zeta| [omega_p]
X_TH_INF = -(E_DP/8)**(2/3)/ZETA_REF              # linear threshold, infinite plasma [zeta_ref]
X_TH_BOX = -0.685                                 # same in the L = 512 box (check_ignition_threshold.py)
WS_IGNITED = 1e-7                                 # sideband energy above which a hold counts as ignited [W_*]
N_BLOCKS = 10                                     # blocks for the error of a late-half mean
WS_SATURATED = 1e-3                               # sideband energy of the saturated state [W_*]
T_SETTLE = 6e4                                    # burst after ignition, excluded [1/omega_p]
NORM = np.pi*E_DP**2/2                            # integral of P over Delta for a linear line


def late_half(path, t_start=0.0):
    """Late-half mean and block error of P_in [omega_p W_*] after t_start, and the final Ws.

    A hold that ignites late is averaged only from T_SETTLE after its sidebands first exceed
    WS_SATURATED, so that neither the quiet phase nor the burst at ignition enters the mean.
    """
    with np.load(path) as data:
        t, P, Ws = data['t'], data['P_in'], data['Ws']
    t_late = t_start + 0.5*(t[-1] - t_start)
    lit = np.flatnonzero((t > t_start) & (Ws > WS_SATURATED))
    if lit.size:
        t_late = max(t_late, t[lit[0]] + T_SETTLE)
    late = t > t_late
    if late.sum() < 10*N_BLOCKS:
        raise RuntimeError(f'{path.name}: only {late.sum()} samples after the state settled')
    blocks = np.array([b.mean() for b in np.array_split(P[late], N_BLOCKS)])
    return float(P[late].mean()), float(blocks.std(ddof=1)/np.sqrt(N_BLOCKS)), float(Ws[-1])


def integrate(xs, Ps, errs):
    """Trapezoid of P over Delta = x zeta_ref, in units of NORM, with the propagated error."""
    order = np.argsort(xs)
    xs, Ps, errs = np.asarray(xs)[order], np.asarray(Ps)[order], np.asarray(errs)[order]
    if np.any(np.diff(xs) <= 0):
        raise ValueError(f'detunings must be distinct; got {xs}')
    weights = np.zeros_like(xs)
    weights[:-1] += np.diff(xs)/2
    weights[1:] += np.diff(xs)/2
    weights *= ZETA_REF
    return float(np.sum(weights*Ps)/NORM), float(np.sqrt(np.sum((weights*errs)**2))/NORM)


# ---- 1. the holds ----------------------------------------------------
holds = {}
for path in sorted(OUT.glob('rhold_x*_L512_*.npz')) + sorted(OUT.glob('hold_x*.npz')):
    with np.load(path) as data:
        x, t_ramp = float(data['x_hold']), float(data['t_ramp'])
    P, err, Ws_end = late_half(path, t_ramp)
    holds[x] = (P, err, Ws_end, path.name)

print('holds (L = 512), late half:')
for x in sorted(holds):
    P, err, Ws_end, name = holds[x]
    state = 'ignited' if Ws_end > WS_IGNITED else 'quiet'
    print(f'  x = {x:+.2f}: P = {1e6*P:6.2f} +- {1e6*err:.2f} e-6, Ws(end) = {Ws_end:.1e}, '
          f'{state}   {name}')
ignited = {x: v for x, v in holds.items() if v[2] > WS_IGNITED}
if not ignited:
    raise RuntimeError('no ignited hold found in review/out; run run_ramp_hold.py first')

# ---- 2. the profile above the resonance ---------------------------------
scan = an.detune_profile(2)
hot = scan['hot']
above = {float(x): (float(P), float(err))
         for x, P, err in zip(hot['x'], hot['P'], hot['P_err']) if x >= 0}
for x in (0.5, 1.0):
    path = OUT / f'long_hot_x{x:+.2f}.npz'
    if path.exists():
        P, err, _ = late_half(path)
        print(f'  hot, x = {x:+.1f}: scan {1e6*above[x][0]:.2f}, long run {1e6*P:.2f} +- '
              f'{1e6*err:.2f} e-6 (long run used)')
        above[x] = (P, err)

zlong = an.load_run('Zlong')
late = zlong['t'] > 0.5*zlong['t'][-1]
blocks = np.array([b.mean() for b in np.array_split(zlong['P_in'][late], N_BLOCKS)])
print(f'  hot, x = +0.0: scan {1e6*above[0.0][0]:.2f}, Zlong late half '
      f'{1e6*zlong["P_in"][late].mean():.2f} e-6 (Zlong used)')
above[0.0] = (float(zlong['P_in'][late].mean()), float(blocks.std(ddof=1)/np.sqrt(N_BLOCKS)))


# ---- 3. the limit --------------------------------------------------------
def limit(x_th):
    """f_inf with a quiet plasma below x_th and the holds between x_th and the resonance.
    The power at x_th is that of the nearest ignited hold (the state jumps at ignition)."""
    xs = [x for x in sorted(ignited) if x > x_th]
    if not xs:
        raise RuntimeError(f'no ignited hold above the threshold {x_th}')
    points = {x: ignited[x][:2] for x in xs}
    points[x_th] = ignited[xs[0]][:2]
    points.update(above)
    xs = sorted(points)
    return integrate(xs, [points[x][0] for x in xs], [points[x][1] for x in xs])


print('\nslow-sweep limit f_inf, 2D, E_DP = 1e-4:')
for name, x_th in (('ignition at the box threshold', X_TH_BOX),
                   ('ignition at the infinite-plasma threshold', X_TH_INF)):
    f, err = limit(x_th)
    print(f'  {name:42s} (x = {x_th:+.3f}): {f:.3f} +- {err:.3f}')

xs = sorted(above)
f_above, err_above = integrate(xs, [above[x][0] for x in xs], [above[x][1] for x in xs])
print(f'  part above the resonance (x >= 0): {f_above:.3f} +- {err_above:.3f}')
f_stored, err_stored = an.f_infinity(2)
print(f'  stored (cold below, hot above): {f_stored:.3f} +- {err_stored:.3f}')
slow = {label: an.deposit_fraction(an.load_run(label)) for label in ('Z2d-w3e-9', 'Z2d-w1e-9',
                                                                    'ZA40')}
print('  slowest sweeps: ' + ', '.join(f'{label} {f:.3f}' for label, f in slow.items()))

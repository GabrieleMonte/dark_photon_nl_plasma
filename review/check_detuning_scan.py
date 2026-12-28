"""
Re-analysis of the fixed-detuning scans behind the slow-sweep limit f_inf (data/detune).

Workflow:
  1. For every scan point, compare the stored late-half mean power with the late-half mean of
     the linear beat of a quiet, undamped plasma switched on at t = 0,
         P(t) = E_DP^2 sin(Delta t)/(2 Delta),
     and flag the points whose density perturbation never grew (max nu_rms < NU_QUIET): they
     are not steady states and their block "errors" are the beat, not statistics.
  2. Recompute f_inf = trapz(P, Delta)/(pi E_DP^2/2) with the quiet points set to zero, for the
     two bracketing assumptions on the approach side: quiet until the first turbulent cold
     point (lower), and turbulent wherever the hot branch absorbs (upper, 2D only).
  3. If review/out/long_*.npz exist (run_offresonance_long.py), print their block means
     against the scan value of the same point.

Units: Delta, zeta [omega_p], P [omega_p W_*], t [1/omega_p].
Output: tables on stdout.
"""

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

import analysis as an


# ---- configuration --------------------------------------------------
T_RUN = 3e4                    # scan run length per point [1/omega_p] (detune_scan.py)
NU_QUIET = 1e-3                # max nu_rms below this: the plasma stayed linear
LONG_DIR = ROOT / 'review' / 'out'


def beat_mean(E_DP, Delta, T=T_RUN):
    """Late-half mean of P = E_DP^2 sin(Delta t)/(2 Delta) over [T/2, T] [omega_p W_*]."""
    return E_DP**2/(2*Delta)*(np.cos(Delta*T/2) - np.cos(Delta*T))/(Delta*T/2)


def trapz_weights(xs):
    """Trapezoid weights of the sorted points xs."""
    w = np.zeros_like(xs)
    w[:-1] += np.diff(xs)/2
    w[1:] += np.diff(xs)/2
    return w


# ---- 1. and 2. the scans ----------------------------------------------
for ndim in (2, 3):
    path = an.DETUNE_DIR / an.DETUNE_FILES[ndim]
    with np.load(path, allow_pickle=True) as data:
        results = dict(data['results'].item())
        zeta_ref = float(data['zeta_ref']) if 'zeta_ref' in data.files else an.ZETA_REF_2D
    E_DP = an.DETUNE_E_DP
    norm = np.pi*E_DP**2/2

    print(f'\n=== {ndim}D scan, zeta_ref = {zeta_ref:.3e} ===')
    print(f'{"branch":6s} {"x":>6s} {"P scan":>11s} {"P_err":>9s} {"linear beat":>11s} '
          f'{"max nu":>7s}  state')
    quiet = {}
    for key in sorted(results, key=lambda key: (key[0], key[1])):
        branch, x = key
        stats = results[key]
        is_quiet = float(stats['nu_max']) < NU_QUIET
        quiet[key] = is_quiet
        beat = beat_mean(E_DP, x*zeta_ref) if x != 0 else np.nan
        if branch == 'cold':
            print(f'{branch:6s} {x:+6.2f} {stats["P"]:11.3e} {stats["P_err"]:9.1e} '
                  f'{beat:11.3e} {float(stats["nu_max"]):7.3f}  '
                  f'{"quiet (linear beat)" if is_quiet else "turbulent"}')

    def profile(keys):
        keys = sorted(keys, key=lambda key: key[1])
        xs = np.array([x for _, x in keys], dtype=float)
        Ps = np.array([0.0 if quiet[key] else float(results[key]['P']) for key in keys])
        Ps_raw = np.array([float(results[key]['P']) for key in keys])
        errs = np.array([0.0 if quiet[key] else float(results[key]['P_err']) for key in keys])
        w = trapz_weights(xs)*zeta_ref
        return (np.sum(w*Ps)/norm, np.sqrt(np.sum((w*errs)**2))/norm, np.sum(w*Ps_raw)/norm)

    hot = [key for key in results if key[0] == 'hot']
    cold = [key for key in results if key[0] == 'cold']
    sweep = [key for key in cold if key[1] < 0] + [key for key in hot if key[1] >= 0]
    f_low, err_low, f_raw = profile(sweep)
    print(f'sweep-like as stored (analysis.f_infinity): {f_raw:.3f}')
    print(f'sweep-like, quiet cold points set to zero : {f_low:.3f} +- {err_low:.3f}')
    quiet_part = f_raw - f_low
    print(f'  share of the stored value that is linear beat: {quiet_part:+.3f}')
    if min(x for _, x in hot) < 0:
        f_up, err_up, _ = profile(hot)
        print(f'all hot (turbulent wherever it can be kept): {f_up:.3f} +- {err_up:.3f}')


# ---- 3. long runs ------------------------------------------------------
files = sorted(LONG_DIR.glob('long_*.npz'))
if files:
    with np.load(an.DETUNE_DIR / an.DETUNE_FILES[2], allow_pickle=True) as data:
        results = dict(data['results'].item())
    print('\n=== long 2D runs (10x the scan length), block means of P_in [1e-6] ===')
    for path in files:
        with np.load(path) as data:
            branch, x = str(data['branch']), float(data['x'])
            P_blocks, nu = data['P_blocks'], data['nu_rms']
            t, P_in = data['t'], data['P_in']
        scan = results[(branch, x)]
        late = P_in[t >= 0.5*t[-1]]
        blocks = np.array([b.mean() for b in np.array_split(late, 10)])
        print(f'{branch:4s} x = {x:+5.2f}: scan {1e6*scan["P"]:6.2f} +- {1e6*scan["P_err"]:.2f}; '
              f'long late half {1e6*late.mean():6.2f} +- '
              f'{1e6*blocks.std(ddof=1)/np.sqrt(10):.2f}; max nu_rms {nu.max():.3f}')
        print('      blocks of 1.5e4: ' + ' '.join(f'{1e6*P:5.1f}' for P in P_blocks))

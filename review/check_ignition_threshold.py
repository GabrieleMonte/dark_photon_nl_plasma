"""
Where does a slow sweep ignite? Linear stability of the adiabatic pump below the resonance.

At fixed detuning Delta the quiet plasma carries the pump E_0 = E_DP/(2 Delta), |E_0|^2 =
E_DP^2/(4 Delta^2). Sidebands +-k along the pump, coupled through the density nu, obey

    (w^2 + 2i Gamma_s w - omega_s^2) (w^2 - delta^2) = (mu/4) k^2 |E_0|^2 cos^2(theta) delta,
    delta = (3/2) k^2 - Delta,   omega_s^2 = mu beta^2 k^2,   Gamma_s = nu_s omega_s,

for k < k_c (no Landau damping); theta is the angle between k and the pump. With Delta = 0
and Gamma_s = 0 this is the relation tested by validate_zakharov.py (V4). Below the resonance
(Delta < 0) the purely growing root appears when |E_0|^2 > 4 beta^2 delta, so in an infinite
plasma (k -> 0) the quiet state is unstable for

    |Delta| < Delta_th = (E_DP^2/(16 beta^2))^(1/3) = (E_DP/8)^(2/3)   for T_i = T_e.

Workflow:
  1. Threshold and growth rate against detuning for E_DP = 1e-4, in an infinite plasma and in
     the boxes used (L = 512, 1024).
  2. Ramp-and-hold runs (run_ramp_hold.py, run_adiabatic_hold.py): measured growth rate of
     each sideband pair against the prediction; late-half absorbed power.
  3. Stored sweeps: the detuning at which the sidebands leave the noise floor against the
     prediction int 2 gamma dt = LAMBDA from the same dispersion relation.

Units: k [1/lambda_De], Delta, gamma, zeta [omega_p], energies [W_*], P [omega_p W_*].
Run from the repository root: python review/check_ignition_threshold.py
"""

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'data'
OUT = ROOT / 'review' / 'out'


# ---- configuration --------------------------------------------------
MU = 1/1836.15267343          # m_e/m_p, as zakharov.me_over_mp
BETA2 = 4.0                   # 1 + 3 T_i/T_e
NU_S = 0.5                    # ion-acoustic damping over frequency (zakharov.nu_s_def)
K_C = 0.25                    # Landau cutoff [1/lambda_De]
ZETA_REF = 6.9e-4             # reference linewidth of the 2D scan at E_DP = 1e-4 [omega_p]
E_REF = 1e-4
M_MODES = 40                  # box harmonics along the pump searched for the fastest
M_SWEEP = 12                  # sideband pairs followed in the sweep prediction
M_HOLD = 3                    # sideband pairs compared in the hold runs
EFOLD_FLOOR = -27.0           # a decaying pair bottoms at round-off, ~1e-27 W_* in the
                              # stable hold against ~4e-16 at the start: ln of the ratio
RISE = 1e3                    # ignition: sidebands at RISE times their noise floor
LAMBDA_SPREAD = 2.0           # uncertainty of the number of e-folds needed
SWEEP_LABELS = ('Zp', 'Zp-s1', 'Zp-s2', 'Z2d-w1e-8', 'Z2d-w3e-9', 'Z2d-w1e-9', 'ZA40', 'Zh',
                'Zh-s1', 'Zh-s2', 'Zw3e-5-A6', 'Zw3e-5-A6-s1', 'Zw3e-5-A11', 'Zw1e-5-A6',
                'Zw3e-6-A6', 'Zw1e-6-A6')


# ---- linear theory ------------------------------------------------------
def growth_rate(k, A2, Delta, cos2=1.0):
    """Largest growth rate [omega_p] of the sideband pair +-k of a driven k = 0 pump.

    k [1/lambda_De] must be below K_C; A2 = |E_0|^2 [W_*]; Delta [omega_p] is the drive
    detuning; cos2 is cos^2 of the angle between k and the pump.
    """
    if not 0 < k < K_C:
        raise ValueError(f'k = {k} is outside (0, k_c = {K_C}); Landau damping is not included')
    delta = 1.5*k**2 - Delta
    ws2 = MU*BETA2*k**2
    Gs = NU_S*np.sqrt(ws2)
    coeffs = [1.0, 2j*Gs, -(ws2 + delta**2), -2j*Gs*delta**2,
              ws2*delta**2 - 0.25*MU*k**2*A2*cos2*delta]
    return float(np.roots(coeffs).imag.max())


def box_growth(Delta, E_DP, L, pump=None):
    """Fastest growth rate [omega_p] and harmonic m among the box modes along the pump."""
    A2 = E_DP**2/(4*Delta**2) if pump is None else pump
    ks = 2*np.pi*np.arange(1, M_MODES + 1)/L
    gammas = np.array([growth_rate(k, A2, Delta) for k in ks if k < K_C])
    return float(gammas.max()), int(gammas.argmax()) + 1


def threshold_infinite(E_DP):
    """|Delta| [omega_p] below which the adiabatic pump is unstable in an infinite plasma."""
    return (E_DP**2/(16*BETA2))**(1/3)


def threshold_box(E_DP, L):
    """|Delta| [omega_p] at which the longest box mode along the pump goes unstable:
    E_DP^2/(4 Delta^2) = 4 beta^2 ((3/2) k_1^2 + |Delta|)."""
    k1 = 2*np.pi/L

    def excess(log_D):
        D = 10**log_D
        return E_DP**2/(4*D**2) - 4*BETA2*(1.5*k1**2 + D)

    lo, hi = np.log10(1e-3*threshold_infinite(E_DP)), np.log10(threshold_infinite(E_DP))
    if excess(lo)*excess(hi) > 0:
        raise RuntimeError(f'no sign change of the box threshold for E_DP = {E_DP}, L = {L}')
    return 10**brentq(excess, lo, hi)


def predicted_ignition(E_DP, wdot, L, Delta_start, n_efolds):
    """Detuning [omega_p] at which the sideband pairs along the pump, each starting from the
    same energy, have together grown by exp(n_efolds) on a sweep that starts at Delta_start
    and moves towards the resonance at |wdot|.

    Each pair m follows its own least-damped root, int 2 gamma_m dt, with the sign kept: the
    seeds decay before the threshold, down to EFOLD_FLOOR at most, and regrow after it.
    Returns nan if the level is not reached before |Delta| falls below 2% of the threshold
    (the adiabatic pump diverges at the resonance).
    """
    D_th = threshold_infinite(E_DP)
    side = np.sign(Delta_start)
    Ds = side*np.linspace(abs(Delta_start), 0.02*D_th, 600)
    ks = 2*np.pi*np.arange(1, M_SWEEP + 1)/L
    ks = ks[ks < K_C]
    gammas = np.array([[growth_rate(k, E_DP**2/(4*D**2), D) for D in Ds] for k in ks])
    steps = np.abs(np.diff(Ds))/abs(wdot)                       # time per interval [1/omega_p]
    efolds = np.zeros((ks.size, Ds.size))
    for i in range(1, Ds.size):
        gained = (gammas[:, i] + gammas[:, i - 1])*steps[i - 1]
        efolds[:, i] = np.maximum(efolds[:, i - 1] + gained, EFOLD_FLOOR)
    level = np.log(np.exp(np.clip(efolds, EFOLD_FLOOR, 700)).sum(axis=0))
    reached = np.flatnonzero(level >= n_efolds)
    if reached.size == 0:
        return np.nan
    return float(Ds[reached[0]])


# ---- 1. thresholds and growth rates at the scan drive ---------------
print(f'threshold |Delta_th|: infinite plasma {threshold_infinite(E_REF):.3e} = '
      f'{threshold_infinite(E_REF)/ZETA_REF:.3f} zeta_ref; L = 512: '
      f'{threshold_box(E_REF, 512.0)/ZETA_REF:.3f}; L = 1024: '
      f'{threshold_box(E_REF, 1024.0)/ZETA_REF:.3f} zeta_ref')

print('\n    x   |E_0|^2   gamma (L = 512)  m   gamma (L = 1024)  m')
for x in (-1.0, -0.8, -0.75, -0.72, -0.7, -0.65, -0.6, -0.55, -0.5, -0.4, -0.25):
    D = x*ZETA_REF
    g512, m512 = box_growth(D, E_REF, 512.0)
    g1024, m1024 = box_growth(D, E_REF, 1024.0)
    print(f'{x:+6.2f}  {E_REF**2/(4*D**2):.2e}    {g512:+.2e}    {m512:2d}    {g1024:+.2e}     {m1024:2d}')


# ---- 2. ramp-and-hold runs ----------------------------------------------
def fitted_rate(t, W, t_min, growing, t_decay=6e4, W_lo=1e-14, W_hi=1e-8):
    """Rate [omega_p] of a mode-pair energy W(t) [W_*] after t_min: for a growing pair the
    fit covers W_lo < W < W_hi before W first exceeds W_hi (the exponential phase), for a
    decaying pair the first t_decay of the hold. nan when fewer than 5 samples qualify."""
    hold = t >= t_min
    if growing:
        above = np.flatnonzero(hold & (W > W_hi))
        stop = above[0] if above.size else t.size
        sel = hold & (W > W_lo) & (W < W_hi) & (np.arange(t.size) < stop)
    else:
        sel = hold & (t < t_min + t_decay) & (W > 0)
    if sel.sum() < 5:
        return np.nan
    return 0.5*np.polyfit(t[sel], np.log(W[sel]), 1)[0]


print('\n--- ramp-and-hold runs: sideband pairs m = 1..3, predicted / measured rate [1e-5] ---')
print('     x      L   ' + '   '.join(f'm = {m}: th    meas' for m in range(1, M_HOLD + 1))
      + '   W0/adiabatic   Ws end   <P_in> late [1e-6]')
for path in sorted(OUT.glob('rhold_x*.npz')) + sorted(OUT.glob('hold_x*.npz')):
    d = np.load(path)
    x, E_DP = float(d['x_hold']), float(d['E_DP'])
    L = float(d['L']) if 'L' in d else 512.0
    t, t_ramp = d['t'], float(d['t_ramp'])
    D = x*float(d['zeta_ref'])
    A2 = E_DP**2/(4*D**2)
    unstable = box_growth(D, E_DP, L)[0] > 0

    cells = []
    for m in range(1, M_HOLD + 1):
        gamma_th = growth_rate(2*np.pi*m/L, A2, D)
        gamma_meas = np.nan
        if 'W_mode' in d:
            gamma_meas = fitted_rate(d['t_mode'], d['W_mode'][:, m - 1], t_ramp, gamma_th > 0)
        cells.append(f'{1e5*gamma_th:+7.2f} {1e5*gamma_meas:+7.2f}')

    early = (t > t_ramp) & (t < t_ramp + 2e4)
    late = t > t_ramp + 0.5*(t[-1] - t_ramp)
    blocks = np.array([b.mean() for b in np.array_split(d['P_in'][late], 10)])
    print(f'{x:+7.2f} {L:6.0f}   ' + '    '.join(cells)
          + f'   {d["W0"][early].mean()/A2:8.3f}      {d["Ws"][-1]:.1e}   '
          f'{1e6*blocks.mean():6.2f} +- {1e6*blocks.std(ddof=1)/np.sqrt(blocks.size):.2f}   '
          f'{"unstable" if unstable else "stable"} (theory)')


# ---- 3. ignition of the stored sweeps -----------------------------------
print('\n--- stored sweeps: detuning where the sidebands reach 1e3 times their floor ---')
print('label            E_DP     wdot     L   Delta_th    observed   predicted (range)      '
      '[Delta/Delta_th]')
rows = {row['label']: row for row in csv.DictReader(open(DATA / 'manifest.csv'))}
for label in SWEEP_LABELS:
    row = rows[label]
    d = np.load(DATA / row['file'])
    E_DP, wdot, L = float(row['E_DP']), float(row['wdot']), float(row['L'])
    t, Ws = d['t'], d['Ws']
    Delta = wdot*(t - float(row['t_cross']))
    D_th = threshold_infinite(E_DP)

    # Noise floor: the level after the Landau-damped part of the seed has decayed.
    quiet = Delta < -1.5*D_th
    if quiet.sum() < 10:
        quiet = np.arange(t.size) < max(10, t.size//50)
    floor = np.median(Ws[quiet][-max(5, quiet.sum()//10):])
    above = np.flatnonzero(Ws > RISE*floor)
    observed = Delta[above[0]]/D_th if above.size else np.nan

    # e-folds needed: one mode pair holds 2/N_modes of the floor (N_modes undamped modes).
    n_modes = K_C**2*L**2/(4*np.pi)
    n_efolds = np.log(RISE*n_modes/2)
    predicted = [predicted_ignition(E_DP, wdot, L, Delta[0], n)/D_th
                 for n in (n_efolds, n_efolds - LAMBDA_SPREAD, n_efolds + LAMBDA_SPREAD)]
    print(f'{label:14s} {E_DP:7.0e} {wdot:8.1e} {L:5.0f}  {D_th:.2e}    {observed:+6.2f}     '
          f'{predicted[0]:+6.2f} ({predicted[1]:+.2f} to {predicted[2]:+.2f})   '
          f'box threshold {-threshold_box(E_DP, L)/D_th:+.2f}')

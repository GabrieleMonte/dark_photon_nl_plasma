"""
Linear ignition threshold of the slowly swept pump in the 3D Zakharov box (and the 2D check).

Same physics as review/check_ignition_threshold.py. At fixed detuning Delta < 0 the quiet plasma
carries the pump E_0 = E_DP/(2 Delta) e_x, |E_0|^2 = E_DP^2/(4 Delta^2). A longitudinal sideband
pair +-k couples to it through the density nu with strength cos^2(theta) = (k_x/k)^2, so

    (w^2 + 2i Gamma_s w - omega_s^2) (w^2 - delta^2) = (mu/4) k^2 |E_0|^2 cos^2(theta) delta,
    delta = (3/2) k^2 - Delta,   omega_s^2 = mu beta^2 k^2,   Gamma_s = nu_s omega_s.

Nothing in this relation depends on the dimension: the pump is the k = 0 mode along e_x in 1D,
2D and 3D, the finite-k field is longitudinal (P_L) in all of them, and the coupling enters
only through k and cos^2(theta). The dimension enters only through the set of box wavevectors
k = (2 pi/L) m, m in Z^ndim. The purely growing root appears when

    |E_0|^2 cos^2(theta) > 4 beta^2 ((3/2) k^2 + |Delta|),

independent of Gamma_s, so the box threshold is the largest |Delta| at which any box mode meets
this condition; it is m = (1, 0, ..., 0), the longest mode along the pump, in any dimension. A
3D box of side L therefore has the same threshold |Delta| [omega_p] as a 2D box of the same L;
only the unit zeta_ref changes (4.64e-4 in 3D against 6.9e-4 in 2D).

Workflow:
  1. Reproduce the 2D number (L = 512 against X_TH_BOX = -0.685 in python/analysis.py).
  2. For each box (3D N = 256, L = 512; 3D N = 192, L = 384; 2D L = 512, 1024): the analytic
     threshold of every box mode below k_c (all angles to the pump), and an independent check
     by bisection on the largest growth rate over all modes with Gamma_s included, which would
     also catch an oscillatory instability ahead of the purely growing one.
  3. Growth rates at candidate 3D hold points and the hold time needed to ignite, calibrated on
     the e-folds the ignited 2D ramp-and-hold runs took (review/out/rhold_*.npz).

Units: k [1/lambda_De], Delta, gamma, zeta [omega_p], |E_0|^2 [W_*], t [1/omega_p].
Output: printed tables; the summary is kept in next_runs/ignition_threshold_3d.txt.
Run from the repository root: python review/check_ignition_threshold_3d.py (CPU only, ~1 min).
"""

import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

from zakharov import me_over_mp, k_c_RN, nu_s_def


# ---- configuration --------------------------------------------------
MU = me_over_mp               # m_e/m_p
TI_OVER_TE = 1.0              # as the runs
BETA2 = 1 + 3*TI_OVER_TE      # beta^2 = 1 + 3 T_i/T_e
NU_S = nu_s_def               # ion-acoustic damping over frequency
K_C = k_c_RN                  # Landau cutoff [1/lambda_De]; modes above it are strongly damped
K_SEED = 0.5                  # seed_noise band 0 < k < K_SEED [1/lambda_De] (zakharov default)
E_DP = 1e-4                   # drive of the 2D and 3D scans
ZETA_REF_2D = 6.9e-4          # 2D reference linewidth at E_DP = 1e-4 [omega_p]
X_TH_BOX_2D = -0.685          # python/analysis.py X_TH_BOX (2D, L = 512) [zeta_ref_2D]
DETUNE_3D = ROOT / 'data' / 'detune' / 'detune_zak3d_Edp1e-04_N256_L512_nus0.5_seed1.npz'
RHOLD_2D = ROOT / 'review' / 'out'
WS_IGNITED = 1e-3             # a hold has ignited once Ws exceeds this [W_*] (analysis.py)
BOXES = (('3D', 3, 256, 512.0), ('3D', 3, 192, 384.0), ('2D', 2, 256, 512.0),
         ('2D', 2, 512, 1024.0))
X_CANDIDATES_3D = (-1.50, -1.20, -1.12, -1.07, -1.04, -1.00, -0.97, -0.95, -0.92, -0.90,
                   -0.85, -0.82, -0.75, -0.60, -0.40)


# ---- linear theory --------------------------------------------------
def growth_rates(ks, cos2s, A2, Delta):
    """Largest growth rate [omega_p] of each sideband pair (k, cos^2 theta) of the pump.

    ks [1/lambda_De] and cos2s are arrays of equal shape with 0 < k < K_C; A2 = |E_0|^2 [W_*];
    Delta [omega_p] is the drive detuning. The quartic is solved as a batch of companion
    matrices; it is the polynomial of check_ignition_threshold.growth_rate.
    """
    ks, cos2s = np.asarray(ks, dtype=float), np.asarray(cos2s, dtype=float)
    if ks.shape != cos2s.shape:
        raise ValueError(f'ks {ks.shape} and cos2s {cos2s.shape} must have the same shape')
    if np.any(ks <= 0) or np.any(ks >= K_C):
        raise ValueError(f'all k must lie in (0, k_c = {K_C}); Landau damping is not included')

    delta = 1.5*ks**2 - Delta
    ws2 = MU*BETA2*ks**2
    Gs = NU_S*np.sqrt(ws2)
    c3, c2 = 2j*Gs, -(ws2 + delta**2)
    c1 = -2j*Gs*delta**2
    c0 = ws2*delta**2 - 0.25*MU*ks**2*A2*cos2s*delta

    companion = np.zeros(ks.shape + (4, 4), dtype=complex)
    companion[..., 0, :] = -np.stack([c3, c2, c1, c0], axis=-1)
    companion[..., 1, 0] = companion[..., 2, 1] = companion[..., 3, 2] = 1.0
    return np.linalg.eigvals(companion).imag.max(axis=-1)


def box_modes(ndim, L):
    """Distinct (k, cos^2 theta, m_x, m_perp^2) of the box modes with 0 < k < K_C.

    The growth rate depends only on k and cos^2 theta = m_x^2/|m|^2, so the modes are reduced
    to distinct pairs (m_x^2, m_perp^2); the pump is along x.
    """
    if ndim not in (1, 2, 3):
        raise ValueError(f'ndim must be 1, 2 or 3; got {ndim}')
    m_max = int(np.ceil(K_C*L/(2*np.pi)))
    axis = np.arange(0, m_max + 1)
    grids = np.meshgrid(*([axis]*ndim), indexing='ij')
    mx2 = grids[0].ravel()**2
    mperp2 = sum(g.ravel()**2 for g in grids[1:]) if ndim > 1 else np.zeros_like(mx2)
    pairs = np.unique(np.stack([mx2, mperp2], axis=1), axis=0)

    ks = 2*np.pi/L*np.sqrt(pairs.sum(axis=1))
    keep = (ks > 0) & (ks < K_C) & (pairs[:, 0] > 0)      # cos^2 = 0 modes do not couple
    pairs, ks = pairs[keep], ks[keep]
    cos2s = pairs[:, 0]/pairs.sum(axis=1)
    return ks, cos2s, np.sqrt(pairs[:, 0]).astype(int), pairs[:, 1]


def mode_threshold(k, cos2):
    """|Delta| [omega_p] below which mode (k, cos2) is unstable: the positive root of
    16 beta^2 D^2 ((3/2) k^2 + D) = E_DP^2 cos^2."""
    def excess(D):
        return E_DP**2*cos2 - 16*BETA2*D**2*(1.5*k**2 + D)

    hi = threshold_infinite()
    if excess(hi) > 0:
        raise RuntimeError(f'mode k = {k}, cos2 = {cos2} unstable beyond the infinite threshold')
    return brentq(excess, 0.0, hi, xtol=1e-16, rtol=1e-13)


def threshold_infinite():
    """|Delta| [omega_p] below which the pump is unstable in an infinite plasma, (E_DP/8)^(2/3)
    for T_i = T_e."""
    return (E_DP**2/(16*BETA2))**(1/3)


def threshold_bisect(ks, cos2s):
    """|Delta| [omega_p] at which the largest growth rate over all modes changes sign, with the
    full quartic (Gamma_s included)."""
    def gmax(D):
        return growth_rates(ks, cos2s, E_DP**2/(4*D**2), -D).max()

    lo, hi = 0.5*threshold_infinite(), 1.2*threshold_infinite()
    if not (gmax(lo) > 0 > gmax(hi)):
        raise RuntimeError('no sign change of the largest growth rate between 0.5 and 1.2 '
                           'Delta_th')
    for _ in range(60):
        mid = 0.5*(lo + hi)
        lo, hi = (mid, hi) if gmax(mid) > 0 else (lo, mid)
    return 0.5*(lo + hi)


def seeded_modes(ndim, L):
    """Number of box modes in the seed band 0 < k < K_SEED (all signs of m)."""
    m_max = int(np.ceil(K_SEED*L/(2*np.pi)))
    axis = np.arange(-m_max, m_max + 1)
    m2 = sum(g**2 for g in np.meshgrid(*([axis]*ndim), indexing='ij'))
    k = 2*np.pi/L*np.sqrt(m2)
    return int(((k > 0) & (k < K_SEED)).sum())


# ---- 0. reference linewidth of the 3D scan --------------------------
if not DETUNE_3D.exists():
    raise FileNotFoundError(f'3D detuning scan not found: {DETUNE_3D}')
ZETA_REF_3D = float(np.load(DETUNE_3D, allow_pickle=True)['zeta_ref'])
D_INF = threshold_infinite()
print(f'zeta_ref: 3D {ZETA_REF_3D:.4e} (from {DETUNE_3D.name}), 2D {ZETA_REF_2D:.2e} omega_p')
print(f'infinite plasma: Delta_th = (E_DP/8)^(2/3) = {D_INF:.4e} omega_p = '
      f'{-D_INF/ZETA_REF_3D:+.3f} zeta_ref_3D = {-D_INF/ZETA_REF_2D:+.3f} zeta_ref_2D')


# ---- 1-2. box thresholds --------------------------------------------
print('\nbox                 modes  fastest-to-ignite m   |Delta_box| [omega_p]  bisect/analytic'
      '   x [zeta_3D]  x [zeta_2D]  Delta/Delta_th')
results = {}
for label, ndim, N, L in BOXES:
    ks, cos2s, mxs, mperp2s = box_modes(ndim, L)
    D_modes = np.array([mode_threshold(k, c) for k, c in zip(ks, cos2s)])
    i_first = int(D_modes.argmax())
    D_box = D_modes[i_first]
    D_bis = threshold_bisect(ks, cos2s)
    results[(ndim, L)] = (ks, cos2s, mxs, mperp2s, D_box)
    name = f'{label} N = {N}, L = {L:.0f}'
    print(f'{name:20s} {ks.size:5d}   (m_x = {mxs[i_first]}, m_perp^2 = {mperp2s[i_first]})'
          f'      {D_box:.4e}          {D_bis/D_box:.6f}        {-D_box/ZETA_REF_3D:+.3f}'
          f'       {-D_box/ZETA_REF_2D:+.3f}        {-D_box/D_INF:+.3f}')

x_2d = -results[(2, 512.0)][4]/ZETA_REF_2D
print(f'\n2D L = 512 reproduction: {x_2d:+.4f} zeta_ref_2D against X_TH_BOX = {X_TH_BOX_2D}')
if abs(x_2d - X_TH_BOX_2D) > 5e-3:
    raise RuntimeError(f'2D threshold {x_2d:+.4f} does not reproduce {X_TH_BOX_2D}')

# Second mode to cross: how far the next one lies (off-axis modes in 3D are not closer).
for ndim, L in ((3, 512.0), (3, 384.0)):
    ks, cos2s, mxs, mperp2s, D_box = results[(ndim, L)]
    D_modes = np.array([mode_threshold(k, c) for k, c in zip(ks, cos2s)])
    order = np.argsort(D_modes)[::-1][:4]
    print(f'{ndim}D L = {L:.0f}, first modes to cross [zeta_3D]: ' + ', '.join(
        f'(m_x {mxs[i]}, m_perp^2 {mperp2s[i]}) {-D_modes[i]/ZETA_REF_3D:+.3f}' for i in order))


# ---- 3. growth rates and ignition times at candidate 3D holds -------
# e-folds of mode energy, 2 gamma t_ign, that the ignited 2D holds needed after the ramp
efolds_2d = []
for path in sorted(RHOLD_2D.glob('rhold_x*.npz')):
    d = np.load(path)
    x, L = float(d['x_hold']), float(d['L'])
    t_ramp = float(d['t_ramp'])
    above = np.flatnonzero(d['Ws'] > WS_IGNITED)
    if above.size == 0:
        continue
    ks, cos2s, *_ = results[(2, L)]
    D = x*float(d['zeta_ref'])
    gamma = growth_rates(ks, cos2s, E_DP**2/(4*D**2), D).max()
    efolds_2d.append(2*gamma*(d['t'][above[0]] - t_ramp))
    print(f'2D hold x = {x:+.2f}, L = {L:.0f}: gamma {gamma:.2e}, ignited after '
          f'{d["t"][above[0]] - t_ramp:.2e}, 2 gamma t = {efolds_2d[-1]:.1f}')
if not efolds_2d:
    raise FileNotFoundError(f'no ignited 2D ramp-and-hold runs in {RHOLD_2D}')
dilution = np.log(seeded_modes(3, 512.0)/seeded_modes(2, 512.0))
efold_lo, efold_hi = min(efolds_2d) + dilution, max(efolds_2d) + dilution
print(f'seed per mode is {np.exp(dilution):.0f}x lower in 3D (ln = {dilution:.1f}): '
      f'3D needs ~{efold_lo:.0f}-{efold_hi:.0f} e-folds of mode energy')

print('\n x_3D   x_2D   Delta/Delta_th   gamma L512   m(x,perp^2)  t_ign [1e5]   '
      'gamma L384   m(x,perp^2)  t_ign [1e5]')
for x in X_CANDIDATES_3D:
    D = x*ZETA_REF_3D
    A2 = E_DP**2/(4*D**2)
    cells = []
    for L in (512.0, 384.0):
        ks, cos2s, mxs, mperp2s, _ = results[(3, L)]
        gammas = growth_rates(ks, cos2s, A2, D)
        i = int(gammas.argmax())
        t_ign = (f'{efold_lo/(2*gammas[i])/1e5:4.1f}-{efold_hi/(2*gammas[i])/1e5:4.1f}'
                 if gammas[i] > 0 else '   quiet ')
        cells.append(f'{gammas[i]:+.2e}    ({mxs[i]:2d},{mperp2s[i]:3d})    {t_ign}')
    print(f'{x:+.2f}  {D/ZETA_REF_2D:+.3f}     {D/D_INF:+.3f}       ' + '    '.join(cells))

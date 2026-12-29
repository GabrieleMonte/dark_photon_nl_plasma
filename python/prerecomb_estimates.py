"""
Pre-recombination DPDM resonance: swept (Landau-Zener) deposit against the spectral-distortion
budget, to re-examine DPDM_COLLISIONS.md's "constraints stay dead" verdict.

Workflow:
  1. Background at each z (x_e = 1, T_e = T_gamma; same conventions as collisions/cosmo_rates.py).
  2. Drive E_DP = v_q/v_th from E_DP^2 = 2 eps^2 rho_DM/(n_e T_e), sweep rate
     wdot = 1.5 H/omega_p [omega_p^2] (omega_p ~ a^-3/2).
  3. Linear Landau-Zener deposit Q_lin = pi E_DP^2/(2 wdot) [W_*] = P_LZ rho_DM, in eps_th = 3 W_*;
     cross-check P_LZ = pi eps^2 m/(3H) (HHS Eq. LZ). Cap at rho_DM if P_LZ > 1.
  4. Budget: Delta rho <= DRHO_MAX rho_gamma (FIRAS mu, y), in eps_th.
  5. Adiabaticity A = |zeta|/sqrt(wdot) for (i) collisional line, |zeta| = nu_ei/(2 omega_p), and
     (ii) the 2D-Zakharov turbulent line, |zeta| = 6.3e-4 (E_DP/1e-4)^0.709.
  6. eps at which f Q_lin meets the budget, for f = 1, 0.6 (2D following) and the range
     F_1D_DONE of the completed slow 1D sweeps.
  7. Compton coupling at the budget-saturating eps: drag nu_C = 4 sigma_T rho_gamma/(3 m_e c)
     against the turbulent width, and the electron heating Delta T_e/T_gamma when the deposit
     is spread over WINDOW |zeta| of sweep and T_e relaxes to T_gamma at 2 nu_C.

Units: n [cm^-3], T [eV], rates [1/s], energies [eV cm^-3] unless stated; E_DP, W in W_* = n T/2.
Output: nothing at import. linear_table, swept_table and compton_table return the tables of
the former script (swept_prerecomb.py) and of the Compton estimate as dicts of arrays.
"""

import numpy as np


# ---- configuration --------------------------------------------------
h = 0.674
Om_c_h2 = 0.120
Om_m, Om_rad = 0.315, 9.2e-5
H0 = 3.2408e-18*h              # [1/s], 100 h km/s/Mpc
nb0 = 2.503e-7                 # [cm^-3]
rho_c0_h2 = 1.0537e4           # critical density / h^2 [eV cm^-3]
rho_gam0 = 0.2606              # [eV cm^-3]
T_gam0 = 2.35e-4               # [eV]
hbar = 6.582e-16               # [eV s]
LNL = 20.0                     # Coulomb log (as cosmo_rates.py)
DRHO_MAX = 6e-5                # FIRAS: mu < 9e-5 (drho/rho = mu/1.4), y < 1.5e-5 (4y)
# 2D Zakharov linewidth |zeta| = ZETA_1E4 (E_DP/1e-4)^ZETA_EXP [omega_p]: the fit of
# analysis.zeta_power_law() (notebook 02), p = 0.709 +- 0.007 (fit) with a +-0.05 systematic
# (review/REVIEW.md #7). The one exponent of every calculation; analysis._qs_profile checks it
# against the fit.
ZETA_1E4, ZETA_EXP = 6.3e-4, 0.709
F_2D = 0.6                     # swept deposit / Q_lin, 2D following (A >~ 5)
# 1D: Q_in/Q_lin of the slow 1D fluid sweeps (E_DP = 1e-4, wdot = 1e-8 to 1e-9, four seeds,
# doubled box, halved step) continued to Delta = +1.2e-2 (review/round2/lead/
# verification_summary.txt). It replaces F_1D_REF = 0.10 at A = 18.4 and Q_in ~ wdot^-s with
# s = 0.43-0.60, read off windows that ended before the deposit was complete (REVIEW_2 H2):
# completed, f shows no decline with A, so it is held constant like the 2D f.
F_1D_DONE = (0.65, 0.99)
EPS_OLD = 1e-8                 # kinetic mixing used in the old verdict (cosmo_rates.py)
Z_LIST = [1e6, 3e5, 1e5, 3e4, 1e4, 3e3]

# Compton estimate
sigT, me_c2, c = 6.652e-25, 5.11e5, 3e10       # cm^2, eV, cm/s
WINDOW = 2.4                   # deposit spans ~2.4 |zeta| (ZA40)


# ---- helpers --------------------------------------------------------
def background(z):
    """n_e [cm^-3], T_e [eV], omega_p [1/s], H [1/s], rho_DM, rho_gam [eV cm^-3], nu_ei [1/s]."""
    n_e = nb0*(1 + z)**3
    T_e = T_gam0*(1 + z)
    omega_p = 5.64e4*np.sqrt(n_e)
    H = H0*np.sqrt(Om_rad*(1 + z)**4 + Om_m*(1 + z)**3)
    rho_DM = Om_c_h2*rho_c0_h2*(1 + z)**3
    rho_gam = rho_gam0*(1 + z)**4
    nu_ei = 2.91e-6*n_e*LNL*T_e**-1.5
    return n_e, T_e, omega_p, H, rho_DM, rho_gam, nu_ei


def deposit(eps, z):
    """Drive, sweep rate, linear LZ deposit [eps_th], P_LZ, budget [eps_th], rho_DM [eps_th]."""
    n_e, T_e, omega_p, H, rho_DM, rho_gam, nu_ei = background(z)
    eps_th = 1.5*n_e*T_e
    E_DP = np.sqrt(2*eps**2*rho_DM/(n_e*T_e))
    wdot = 1.5*H/omega_p                                   # [omega_p^2]
    Q_lin = np.pi*E_DP**2/(2*wdot)*(n_e*T_e/2)/eps_th       # [eps_th]
    P_LZ = np.pi*eps**2*omega_p/(3*H)                       # m_A' = omega_p (rad/s cancels)
    return E_DP, wdot, Q_lin, P_LZ, DRHO_MAX*rho_gam/eps_th, rho_DM/eps_th


def _check_redshifts(zs):
    """Redshifts as a 1D float array; they must be finite and positive."""
    zs = np.atleast_1d(np.asarray(zs, dtype=float))
    if zs.ndim != 1 or not np.all(np.isfinite(zs)) or np.any(zs <= 0):
        raise ValueError(f'redshifts must be a 1D set of finite, positive values; got {zs}')
    return zs


def _check_positive(name, value):
    """A scalar parameter that must be finite and positive."""
    if not (np.isfinite(value) and value > 0):
        raise ValueError(f'{name} must be finite and positive; got {value}')


# ---- tables ---------------------------------------------------------
def linear_table(eps=EPS_OLD, zs=Z_LIST):
    """Linear swept deposit against the budget at fixed kinetic mixing (the old verdict).

    Parameters
    ----------
    eps : float
        Kinetic mixing.
    zs : sequence of float
        Resonance redshifts.

    Returns
    -------
    table : dict of ndarray, one entry per redshift
        'z'; 'm' = hbar omega_p, the resonant mass m_A' [eV]; 'E_DP' = v_q/v_th;
        'wdot' [omega_p^2]; 'P_LZ', the Landau-Zener conversion probability; 'Q_lin', the
        linear deposit [eps_th]; 'cap' = rho_DM [eps_th]; 'budget' [eps_th].
    """
    _check_positive('eps', eps)
    rows = []
    for z in _check_redshifts(zs):
        n_e, T_e, omega_p, H, rho_DM, rho_gam, nu_ei = background(z)
        E_DP, wdot, Q_lin, P_LZ, budget, cap = deposit(eps, z)
        rows.append((z, omega_p*hbar, E_DP, wdot, P_LZ, Q_lin, cap, budget))

    keys = ('z', 'm', 'E_DP', 'wdot', 'P_LZ', 'Q_lin', 'cap', 'budget')
    return dict(zip(keys, np.array(rows).T))


def swept_table(f=F_2D, zs=Z_LIST):
    """Budget-saturating kinetic mixing for a swept fraction f, and the line widths there.

    Parameters
    ----------
    f : float
        Swept deposit over Q_lin of the 2D/3D plasma (default F_2D = 0.6).
    zs : sequence of float
        Resonance redshifts.

    Returns
    -------
    table : dict of ndarray, one entry per redshift
        'z'; 'm' = hbar omega_p [eV];
        'eps_f1', 'eps_f': eps at which Q_lin and f Q_lin meet the budget;
        'E_DP': drive at eps_f; 'sqrt_wdot' [omega_p];
        'zeta_col', 'A_col': collisional line nu_ei/(2 omega_p) and its adiabaticity;
        'zeta_nl', 'A_nl': 2D-Zakharov turbulent line at E_DP and its adiabaticity;
        'W0_nl': steady uniform mode E_DP^2/(4 zeta_nl^2) [W_*];
        'f_1D', 'eps_1D': shape (n, 2), the two ends of F_1D_DONE (the completed 1D
        sweeps) and the eps that meets the budget with each.
    """
    _check_positive('f', f)
    rows, f_1Ds, eps_1Ds = [], [], []
    for z in _check_redshifts(zs):
        n_e, T_e, omega_p, H, rho_DM, rho_gam, nu_ei = background(z)
        _, wdot, Q1, _, budget, _ = deposit(1.0, z)            # Q_lin ~ eps^2
        eps_1 = np.sqrt(budget/Q1)
        eps_f = np.sqrt(budget/(f*Q1))
        E_DP = deposit(eps_f, z)[0]
        zeta_col = nu_ei/(2*omega_p)
        zeta_nl = ZETA_1E4*(E_DP/1e-4)**ZETA_EXP
        A_col, A_nl = zeta_col/np.sqrt(wdot), zeta_nl/np.sqrt(wdot)
        W0_nl = E_DP**2/(4*zeta_nl**2)                          # steady uniform mode [W_*]
        f1 = list(F_1D_DONE)
        eps_1D = [np.sqrt(budget/(f_1*Q1)) for f_1 in F_1D_DONE]

        rows.append((z, omega_p*hbar, eps_1, eps_f, E_DP, np.sqrt(wdot), zeta_col, A_col,
                     zeta_nl, A_nl, W0_nl))
        f_1Ds.append(f1)
        eps_1Ds.append(eps_1D)

    keys = ('z', 'm', 'eps_f1', 'eps_f', 'E_DP', 'sqrt_wdot', 'zeta_col', 'A_col', 'zeta_nl',
            'A_nl', 'W0_nl')
    table = dict(zip(keys, np.array(rows).T))
    table['f_1D'] = np.array(f_1Ds)
    table['eps_1D'] = np.array(eps_1Ds)
    return table


def compton_table(f=F_2D, window=WINDOW, zs=Z_LIST, eps_lin=None):
    """Compton coupling during the crossing, at the bound on eps for a fraction f.

    The deposit, f Q_lin(eps) = Q_lin(eps_lin) with eps = eps_lin/sqrt(f), is spread over
    `window` |zeta| of sweep; the electrons feel the drag nu_C = 4 sigma_T c rho_gamma/(3 m_e
    c^2) and relax to T_gamma at 2 nu_C. Without eps_lin the linear bound is the one that
    saturates the budget, and the deposit is the whole budget.

    Parameters
    ----------
    f : float
        Swept deposit over Q_lin (default F_2D = 0.6).
    window : float
        Detuning range over which the deposit arrives [|zeta|] (2.4 in ZA40).
    zs : sequence of float
        Resonance redshifts.
    eps_lin : sequence of float or None
        Linear bound on eps at each redshift (a published curve); None uses the budget.

    Returns
    -------
    table : dict of ndarray, one entry per redshift
        'z'; 'm' = hbar omega_p [eV]; 'eps', 'E_DP', 'zeta_nl' at the bound;
        't_LZ' = 1/(sqrt(wdot) omega_p) [s]; 'A_nl';
        't_dep' = window zeta_nl/(wdot omega_p), the deposit time [s];
        't_relax' = 1/(2 nu_C), the T_e relaxation time [s];
        'drag_over_zeta' = nu_C/(zeta_nl omega_p), drag over the turbulent width;
        'dT_over_T' = (deposit/t_dep)/(2 nu_C) [eps_th], i.e. Delta T_e/T_gamma;
        'nu_ei_t_dep', electron-ion collisions during the deposit.
    """
    _check_positive('f', f)
    _check_positive('window', window)
    zs = _check_redshifts(zs)
    if eps_lin is not None:
        eps_lin = np.atleast_1d(np.asarray(eps_lin, dtype=float))
        if eps_lin.shape != zs.shape or not np.all(np.isfinite(eps_lin) & (eps_lin > 0)):
            raise ValueError(f'eps_lin must be finite, positive and match zs {zs.shape}; got '
                             f'{eps_lin}')
    rows = []
    for i, z in enumerate(zs):
        n_e, T_e, w_p, H, rho_DM, rho_gam, nu_ei = background(z)
        _, wdot, Q1, _, budget, _ = deposit(1.0, z)            # Q_lin ~ eps^2
        dep = budget if eps_lin is None else Q1*eps_lin[i]**2   # f Q_lin at the bound [eps_th]
        eps = np.sqrt(dep/(f*Q1))
        E = deposit(eps, z)[0]
        zeta = ZETA_1E4*(E/1e-4)**ZETA_EXP
        A = zeta/np.sqrt(wdot)
        t_LZ = 1/(np.sqrt(wdot)*w_p)
        t_dep = window*zeta/wdot/w_p                             # [s]
        nuC = 4*sigT*c*rho_gam/(3*me_c2)                         # drag [1/s]
        G_C = 2*nuC                                              # T_e relaxation [1/s]
        rate = dep/t_dep                                         # [eps_th/s]
        rows.append((z, w_p*hbar, eps, E, zeta, t_LZ, A, t_dep, 1/G_C, nuC/(zeta*w_p),
                     rate/G_C, nu_ei*t_dep))

    keys = ('z', 'm', 'eps', 'E_DP', 'zeta_nl', 't_LZ', 'A_nl', 't_dep', 't_relax',
            'drag_over_zeta', 'dT_over_T', 'nu_ei_t_dep')
    return dict(zip(keys, np.array(rows).T))

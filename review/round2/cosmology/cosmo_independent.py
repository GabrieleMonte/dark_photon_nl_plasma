"""
Independent re-derivation of the cosmological inputs of prerecomb_estimates.py.

Own constants (CODATA 2018, Planck 2018 TT,TE,EE+lowE+lensing), own formulas. The module is
imported read-only at the end, only to print its numbers beside mine.

Units: cgs + eV. n [cm^-3], T [eV], rates [1/s], energy densities [eV cm^-3].
"""
import sys

import numpy as np

sys.dont_write_bytecode = True

# ---- constants (CODATA 2018) ----------------------------------------
_c_ = 2.99792458e10            # [cm/s]
_hbar_ = 6.582119569e-16       # [eV s]
_kB_ = 8.617333262e-5          # [eV/K]
_alpha_ = 1/137.035999084
_me_ = 510998.95               # m_e c^2 [eV]
_mp_ = 938.27208816e6          # m_p c^2 [eV]
_mH_ = 938.78307e6             # hydrogen atom [eV]
_mHe_ = 3728.4013e6            # helium-4 atom [eV]
_hbarc_ = _hbar_*_c_           # [eV cm]
_sigT_ = 6.6524587321e-25      # [cm^2]
_Mpc_ = 3.0856775814913673e24  # [cm]
_G_ = 6.67430e-8               # [cm^3 g^-1 s^-2]
_eV_g_ = 1.782661921e-33       # 1 eV/c^2 in g

# ---- cosmology (Planck 2018) ----------------------------------------
h = 0.6736
Ob_h2, Oc_h2 = 0.02237, 0.1200
T_cmb = 2.7255                 # [K]
Yp = 0.2454
Neff = 3.046

H100 = 1e7/_Mpc_                                    # 100 km/s/Mpc [1/s]
rho_c_h2 = 3*H100**2/(8*np.pi*_G_)/_eV_g_           # [eV cm^-3]
T0 = _kB_*T_cmb                                     # [eV]
rho_g0 = np.pi**2/15*T0**4/_hbarc_**3               # [eV cm^-3]
Og_h2 = rho_g0/rho_c_h2
Or_h2 = Og_h2*(1 + 7/8*(4/11)**(4/3)*Neff)
Om = (Ob_h2 + Oc_h2)/h**2 + 0.06/93.14/h**2         # with one 0.06 eV neutrino
Or = Or_h2/h**2
nH0 = (1 - Yp)*Ob_h2*rho_c_h2/_mH_                  # hydrogen nuclei today [cm^-3]
nHe0 = Yp*Ob_h2*rho_c_h2/_mHe_
nb_over_mp0 = Ob_h2*rho_c_h2/_mp_                    # rho_b/m_p


def H_of_z(z):
    return H100*h*np.sqrt(Or*(1 + z)**4 + Om*(1 + z)**3 + (1 - Om - Or))


def omega_p(n_e):
    """Plasma frequency [rad/s] = sqrt(4 pi alpha hbar c n_e/m_e) c."""
    return np.sqrt(4*np.pi*_alpha_*_hbarc_*n_e/_me_)*_c_


def coulomb_log(n_e, T):
    """NRL e-i Coulomb logarithm (T in eV, n in cm^-3)."""
    if T > 10:
        return 24 - np.log(np.sqrt(n_e)/T)
    return 23 - np.log(np.sqrt(n_e)*T**-1.5)


def nu_ei(n_e, T, lnL, Zeff=1.0):
    """Electron-ion momentum-transfer rate (Spitzer/NRL) [1/s]:
    (4 sqrt(2 pi)/3) n_e Zeff e^4 lnL/(m_e^1/2 T^3/2)."""
    e2 = _alpha_*_hbarc_                                  # e^2 [eV cm]
    return 4*np.sqrt(2*np.pi)/3*n_e*Zeff*e2**2*lnL/(np.sqrt(_me_)*T**1.5)*_c_


def nu_compton(rho_g):
    """Compton drag rate on a slow electron [1/s]: 4 sigma_T rho_gamma/(3 m_e c)."""
    return 4*_sigT_*rho_g*_c_/(3*_me_)


def J_bb(z):
    return np.exp(-(z/1.98e6)**2.5)


def J_y(z):
    return 1/(1 + ((1 + z)/6e4)**2.58)


def J_mu(z):
    return 1 - np.exp(-((1 + z)/5.8e4)**1.88)


def firas_budget(z, mu_max=9e-5, y_max=1.5e-5):
    """Largest Delta rho/rho_gamma injected at z allowed by FIRAS |mu|, |y| with the
    Chluba (2016) Green's-function visibilities (mu = 1.401 J_bb J_mu Drho/rho,
    y = J_bb J_y Drho/rho/4), each limit applied separately."""
    lim_mu = mu_max/(1.401*J_bb(z)*J_mu(z))
    lim_y = 4*y_max/(J_bb(z)*J_y(z))
    return np.minimum(lim_mu, lim_y)


def state(z, helium='full'):
    """n_e for helium = 'module' (n_e = rho_b/m_p), 'full' (H+, He++), 'HeII' (H+, He+),
    'HeI' (H+ only)."""
    zp = (1 + z)**3
    n_e = {'module': nb_over_mp0, 'full': nH0 + 2*nHe0, 'HeII': nH0 + nHe0, 'HeI': nH0}[helium]*zp
    n_ion = (nH0 + nHe0)*zp
    T = T0*(1 + z)
    return n_e, n_ion, T


if __name__ == '__main__':
    print(f'H100 = {H100:.5e} 1/s  (module after the uncommitted change: 3.2408e-18; before: '
          f'2.13e-18)')
    print(f'rho_c/h^2 = {rho_c_h2:.5e} eV/cm^3 (module 1.0537e4)')
    print(f'T0 = {T0:.4e} eV (module 2.35e-4); rho_gamma0 = {rho_g0:.4f} eV/cm^3 (module 0.2606)')
    print(f'Omega_r = {Or:.3e} (module 9.2e-5); Omega_m = {Om:.4f} (module 0.315)')
    print(f'rho_b/m_p = {nb_over_mp0:.4e} (module nb0 = 2.503e-7, used as n_e)')
    print(f'n_H0 = {nH0:.4e}, n_He0 = {nHe0:.4e}; n_e0: H+He++ {nH0 + 2*nHe0:.4e}, H+He+ '
          f'{nH0 + nHe0:.4e}, H only {nH0:.4e}')
    print(f'  n_e(module)/n_e(true): {2.503e-7/(nH0 + 2*nHe0):.3f} (z>~6000), '
          f'{2.503e-7/(nH0 + nHe0):.3f} (2500<z<6000), {2.503e-7/nH0:.3f} (z<~2000, x_e=1)')
    print(f'omega_p coefficient: {omega_p(1.0):.4e} sqrt(n_e) rad/s (module 5.64e4); '
          f'hbar omega_p = {omega_p(1.0)*_hbar_:.4e} sqrt(n_e) eV')
    print(f'nu_ei coefficient: {nu_ei(1.0, 1.0, 1.0):.4e} n lnL T^-1.5 (module 2.91e-6)')
    print(f'rel. shift coefficient: d omega/omega = -(5/4) T/m_e c^2 (from <(1 - v^2/3c^2)/gamma>'
          f' = 1 - (5/2) T/mc^2)')

    sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
    import prerecomb_estimates as pe

    DRHO = 6e-5
    F = 0.6
    print('\n=== number by number at the module redshifts (mine uses the same n_e = rho_b/m_p '
          'convention in column "mine*", and true n_e with helium in column "He") ===')
    for z in pe.Z_LIST:
        n_m, T_m, wp_m, H_m, rdm_m, rg_m, nuei_m = pe.background(z)
        hel = 'full' if z > 6500 else 'HeII'
        out = {}
        for tag, he in (('mine*', 'module'), ('He', hel)):
            n_e, n_ion, T = state(z, he)
            wp = omega_p(n_e)
            H = H_of_z(z)
            rdm = Oc_h2*rho_c_h2*(1 + z)**3
            rg = rho_g0*(1 + z)**4
            lnL = coulomb_log(n_e, T)
            Zeff = 1.0 if he == 'module' else (nH0 + (4 if he == 'full' else 1)*nHe0)*(1+z)**3/n_e
            nuei = nu_ei(n_e, T, lnL, Zeff)
            wdot = 1.5*H/wp
            PLZ1 = np.pi*wp/(3*H)                       # P_LZ/eps^2
            eps1 = np.sqrt(DRHO*rg/(PLZ1*rdm))          # f = 1
            epsf = eps1/np.sqrt(F)
            E = np.sqrt(2*epsf**2*rdm/(n_e*T))
            zeta = 6.3e-4*(E/1e-4)**0.70
            t_dep = 2.4*zeta/wdot/wp
            nuC = nu_compton(rg)
            dT = DRHO*rg/(1.5*n_e*T)/t_dep/(2*nuC)
            R0 = 1.25*T/_me_*dT/zeta
            t_eq = 1/(2*_me_/_mp_*nuei)                 # e-p temperature equilibration [s]
            out[tag] = dict(n_e=n_e, T=T, wp=wp, m=wp*_hbar_, H=H, rdm=rdm, rg=rg, nuei=nuei,
                            lnL=lnL, wdot=wdot, eps1=eps1, epsf=epsf, E=E, zeta=zeta,
                            A=zeta/np.sqrt(wdot), t_dep=t_dep, t_relax=1/(2*nuC),
                            drag=nuC/(zeta*wp), dT=dT, R0=R0, t_eq=t_eq,
                            zcol=nuei/(2*wp), budget_th=DRHO*rg/(1.5*n_e*T))
        mod = pe.compton_table(zs=[z])
        sw = pe.swept_table(zs=[z])
        modv = dict(n_e=n_m, T=T_m, wp=wp_m, m=wp_m*pe.hbar, H=H_m, rdm=rdm_m, rg=rg_m,
                    nuei=nuei_m, lnL=pe.LNL, wdot=sw['sqrt_wdot'][0]**2, eps1=sw['eps_f1'][0],
                    epsf=sw['eps_f'][0], E=sw['E_DP'][0], zeta=sw['zeta_nl'][0],
                    A=sw['A_nl'][0], t_dep=mod['t_dep'][0], t_relax=mod['t_relax'][0],
                    drag=mod['drag_over_zeta'][0], dT=mod['dT_over_T'][0],
                    R0=1.25*T_m/pe.me_c2*mod['dT_over_T'][0]/mod['zeta_nl'][0], t_eq=np.nan,
                    zcol=sw['zeta_col'][0], budget_th=pe.deposit(1.0, z)[4])
        print(f'\n--- z = {z:.0e} ---   {"quantity":10s} {"module":>11s} {"mine*":>11s} '
              f'{"ratio":>7s} {"He":>11s} {"ratio":>7s}')
        for k in modv:
            a, b, cc = modv[k], out['mine*'][k], out['He'][k]
            print(f'{"":14s}{k:10s} {a:11.4e} {b:11.4e} {b/a:7.3f} {cc:11.4e} {cc/a:7.3f}')
        print(f'{"":14s}crude budget 6e-5 vs Green\'s-function FIRAS budget {firas_budget(z):.2e}'
              f' -> eps x {np.sqrt(firas_budget(z)/DRHO):.2f}')

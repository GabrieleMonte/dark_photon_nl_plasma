"""
Corrected self-consistent weakening F = eps/eps_lin at the redshifts quoted in SUMMARY.md.

Bound condition (budget fixed): f_inf R F^2 = 1, i.e. R(D_param, sigma) s^2 = 1, s = F/F0, with
the model inputs at the drive of the bound:
    sigma   = sigma0 s^(-2a)            (line wider by s^(2a))
    D_param = D0 s^(2-2a)               (heating WITHOUT shift: unshifted deposit ~ eps^2)
The repository uses D_param = D0 s^(-2a) instead (the realised, budget-limited heating).

Three evaluations of R:
  (A) the repository's quasi_static_deposit (clipped 16-point profile), first crossing in s;
  (B) own foldover implementation on the core-only profile (noise wings zeroed);
  (C) the G6 runs themselves: R = f/f_ref at R_param = sigma D = 1.94, 9.69, 48.5 (D = 7.18),
      log-log interpolation, power-law continuation beyond 48.5, linear in R_param below 1.94
      towards R = 1 at R_param = 0 (one-parameter reading; D-dependence ignored).
"""
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an
import prerecomb_estimates as pe
import qs_own

W = pe.WINDOW
us, gs, a, f_inf = an._qs_profile()
gs_core = np.where((us >= -0.5) & (us <= 1.5), gs, 0.0)
F0 = f_inf**-0.5
GRID = (2001, 4001, 1e12)
f0_repo = an.quasi_static_deposit(0.0, window=W, grid=GRID)['f']
f0_core = qs_own.deposit(0.0, 0.0, us, gs_core, a, f_inf, W)['f']

R_RUN = np.array([1.94, 9.69, 48.47])
F_RUN = np.array([0.413, 0.146, 0.054])


def R_repo(D, sig):
    return an.quasi_static_deposit(D, sig, window=W, grid=GRID)['f']/f0_repo


def R_core(D, sig):
    return qs_own.deposit(D, sig, us, gs_core, a, f_inf, W, n_u=800001)['f']/f0_core


def R_runs(D, sig):
    Rp = D*sig
    if Rp <= R_RUN[0]:
        return 1 + (F_RUN[0] - 1)*Rp/R_RUN[0]
    if Rp >= R_RUN[-1]:
        slope = np.log(F_RUN[-1]/F_RUN[-2])/np.log(R_RUN[-1]/R_RUN[-2])
        return F_RUN[-1]*(Rp/R_RUN[-1])**slope
    return np.exp(np.interp(np.log(Rp), np.log(R_RUN), np.log(F_RUN)))


def first_crossing(Rfun, D0, sigma0, power, ls_max=7.0, n=57):
    """Smallest s >= ~1 with R s^2 = 1 on a log grid, refined by bisection; nan if none."""
    lss = np.linspace(-0.2, ls_max, n)
    prev = None
    for ls in lss:
        s = np.exp(ls)
        try:
            h = np.log(max(Rfun(D0*s**power, sigma0*s**(-2*a)), 1e-300)) + 2*ls
        except RuntimeError:
            return np.nan
        if prev is not None and prev[1] < 0 <= h:
            lo, hi = prev[0], ls
            for _ in range(12):
                mid = 0.5*(lo + hi)
                sm = np.exp(mid)
                hm = np.log(max(Rfun(D0*sm**power, sigma0*sm**(-2*a)), 1e-300)) + 2*mid
                lo, hi = (mid, hi) if hm < 0 else (lo, mid)
            return np.exp(0.5*(lo + hi))
        if prev is None and h >= 0:
            return s
        prev = (ls, h)
    return np.nan


if __name__ == '__main__':
    m_per = pe.background(0.0)[2]*pe.hbar
    z_list = [3e5, 1e5, 3e4, 1e4, 3e3, (1e-9/m_per)**(2/3) - 1]
    quoted = [1.3, 1.7, 2.6, 3.9, 6.9, 10.0]
    tab = pe.compton_table(f=f_inf, zs=z_list)
    print(f'{"z":>9s} {"m[eV]":>9s} {"D0":>9s} {"R0":>7s} | {"quoted":>6s} {"F repo":>7s} | '
          f'{"F (A)":>7s} {"F (B)":>7s} {"F (C)":>7s} | {"R_param at (C)":>14s} {"D_param at (C)":>14s}')
    for z, q, m, D0, zeta0 in zip(z_list, quoted, tab['m'], tab['dT_over_T'], tab['zeta_nl']):
        theta0 = pe.background(z)[1]/pe.me_c2
        sigma0 = 1.25*theta0/zeta0
        Frepo = an.self_detuned_factor(D0, zeta0, theta0, window=W, grid=(2001, 3001, 1e8))['F']
        out = []
        for Rfun in (R_repo, R_core, R_runs):
            s = first_crossing(Rfun, D0, sigma0, 2 - 2*a)
            out.append(s)
        sC = out[2]
        print(f'{z:9.3e} {m:9.2e} {D0:9.3e} {D0*sigma0:7.3g} | {q:6.1f} {Frepo:7.2f} | '
              + ' '.join(f'{F0*s:7.1f}' if np.isfinite(s) else f'{"none":>7s}' for s in out)
              + f' | {D0*sigma0*sC**(2 - 4*a):14.3g} {D0*sC**(2 - 2*a):14.3g}', flush=True)

    print('\nD-dependence of the repository model at fixed R_param = sigma D (validated only at '
          'D = 7.18): R = f/f(0)')
    print(f'{"R_param":>8s} ' + ' '.join(f'{"D=" + format(D, "g"):>10s}' for D in (0.1, 0.6, 7.18, 100,
                                                                                 2000)))
    for Rp in (2, 10, 50):
        print(f'{Rp:8.0f} ' + ' '.join(f'{R_repo(D, Rp/D):10.4f}' for D in (0.1, 0.6, 7.18, 100, 2000)))

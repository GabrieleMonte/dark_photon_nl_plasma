"""
Lead check of python/analysis.py:self_detuned_factor (read-only import of the repository).

Question: at the bound returned by the repository, F = eps/eps_lin, does the quasi-static
model deposit the budget when it is given the heating that this eps produces?

quasi_static_deposit(D, sigma) takes D = mean heating WITHOUT shift, K = D/g_mean ~ E^2/|zeta|.
With s = F/F0 scaling the drive (eps ~ s), |zeta| ~ s^(2a), the unshifted heating is
D0 s^(2 - 2a) and sigma = sigma0 s^(-2a). The repository uses D0 s^(-2a).
"""
import sys

import numpy as np

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an                      # noqa: E402
import prerecomb_estimates as pe           # noqa: E402

GRID = (3001, 4001, 1e9)                   # coarser than an.QS_GRID, for speed
ZS = [3e5, 1e5, 3e4, 1e4, 3e3]
F_SCAN = np.geomspace(1.0, 400.0, 27)      # trial eps/eps_lin


def budget_ratio(F, D0, sigma0, a, f_inf, f0, power):
    """Deposit over budget at eps = F eps_lin, with D = D0 s^power and sigma = sigma0 s^(-2a)."""
    s = F*np.sqrt(f_inf)
    D, sigma = D0*s**power, sigma0*s**(-2*a)
    R = an.quasi_static_deposit(D, sigma, window=pe.WINDOW, grid=GRID)['f']/f0
    return f_inf*R*F**2


_, _, a, f_inf = an._qs_profile()
f0 = an.quasi_static_deposit(0.0, window=pe.WINDOW, grid=GRID)['f']
print(f'a = {a:.4f}, f_inf = {f_inf:.4f}, f(0, 0) = {f0:.4f}')

for z in ZS:
    tab = pe.compton_table(f=f_inf, zs=[z])
    D0, zeta0 = tab['dT_over_T'][0], tab['zeta_nl'][0]
    theta0 = pe.background(z)[1]/pe.me_c2
    sigma0 = 1.25*theta0/zeta0

    repo = an.self_detuned_factor(D0, zeta0, theta0, window=pe.WINDOW, grid=GRID)
    F_repo = repo['F']
    as_coded = budget_ratio(F_repo, D0, sigma0, a, f_inf, f0, -2*a)
    consistent = budget_ratio(F_repo, D0, sigma0, a, f_inf, f0, 2 - 2*a)

    # consistent solve: first F on the scan at which the deposit reaches the budget
    ratios = np.array([budget_ratio(F, D0, sigma0, a, f_inf, f0, 2 - 2*a) for F in F_SCAN])
    above = np.flatnonzero(ratios >= 1)
    if above.size and above[0] > 0:
        i = above[0]
        F_fix = np.exp(np.interp(0.0, np.log(ratios[i - 1:i + 1]), np.log(F_SCAN[i - 1:i + 1])))
        solved = f'{F_fix:.2f}'
    elif above.size:
        solved = f'<= {F_SCAN[0]:.2f}'
    else:
        solved = f'none up to {F_SCAN[-1]:.0f} (max deposit/budget {ratios.max():.3f})'

    print(f'z = {z:.0e}: D0 = {D0:.3g}, shift/linewidth at f_inf = {sigma0*D0:.3g} | '
          f'repo F = {F_repo:.2f} | deposit/budget at repo F: as coded {as_coded:.3f}, '
          f'consistent {consistent:.3f} | consistent F = {solved}')
    print('      scan F:', np.array2string(F_SCAN[::3], precision=1),
          '\n      dep/budget:', np.array2string(ratios[::3], precision=3))

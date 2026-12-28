"""Finding 2 propagation: eps/eps_lin with self-detuning at the redshifts SUMMARY.md quotes,
with the corrected and the old H0 (the repository's own functions, scratch copy)."""
import sys
import numpy as np
sys.path.insert(0, '/tmp/claude-115361/s/359166081400/scratchpad/audit/rc/python')
import analysis as an
import prerecomb_estimates as pe

GRID = (2001, 3001, 1e6)
f_inf = an.f_infinity(2)[0]
zs = np.array([1e6, 3e5, 1e5, 3e4, 1e4, 3e3])
for name, H0 in (('fixed', 3.2408e-18*pe.h), ('old', 2.13e-18*pe.h)):
    pe.H0 = H0
    tab = pe.compton_table(f=f_inf, zs=zs)
    out = []
    for z, D, zeta in zip(zs, tab['dT_over_T'], tab['zeta_nl']):
        theta0 = pe.background(z)[1]/pe.me_c2
        r = an.self_detuned_factor(D, zeta, theta0, window=pe.WINDOW, grid=GRID)
        out.append(r['F'])
    print(name, 'H0 =', H0, ' eps/eps_lin at z =', zs, ':', np.round(out, 3))
    print('   dT/T:', tab['dT_over_T'], ' t_dep/t_relax min:', (tab['t_dep']/tab['t_relax']).min(),
          'at z =', zs[np.argmin(tab['t_dep']/tab['t_relax'])],
          ' per z:', np.round(tab['t_dep']/tab['t_relax'], 1))
    sw = pe.swept_table(f=0.6, zs=zs)
    print('   eps(f=0.6):', sw['eps_f'], ' E_DP:', sw['E_DP'], ' A_nl:', sw['A_nl'],
          ' A_col:', sw['A_col'])

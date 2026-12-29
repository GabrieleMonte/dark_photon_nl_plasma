import sys, os, numpy as np
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
os.chdir('/global/u1/g/gab97/entity/dark_photon_nl_plasma/notebooks')
import analysis as an, prerecomb_estimates as pe
fit = an.zeta_power_law(); print({k: fit[k] for k in fit if k not in ('labels',)})
amp, ex = fit.get('amplitude'), fit['exponent']
for E in (1e-4, 1e-6, 4e-10):
    print(E, 'fit zeta', amp*E**ex, ' pe zeta', pe.ZETA_1E4*(E/1e-4)**0.7)
# z=4 linear-curve drive
z=4; n_b = pe.nb0*(1+z)**3; n_e = 0.82*n_b
H = pe.H0*np.sqrt(pe.Om_rad*(1+z)**4 + pe.Om_m*(1+z)**3 + 1 - pe.Om_m); w_p = 5.64e4*np.sqrt(n_e)
rho = pe.Om_c_h2*pe.rho_c0_h2*(1+z)**3; wdot = 1.5*H/w_p
eps_lin = np.sqrt(n_b*3*H/(np.pi*rho*w_p)); E_lin = eps_lin*np.sqrt(2*rho/(n_e*0.86))
K = 1.25/(1.5*0.82)/pe.me_c2         # (5/4) dT_budget/mc^2, electrons only
print('eps_lin', eps_lin, 'E_lin', E_lin, 'K', K, 'R_lin(pe)', K/(pe.ZETA_1E4*(E_lin/1e-4)**0.7),
      'R_lin(fit)', K/(amp*E_lin**ex))
for c in (2.30, 1.9):
    for lab, zf, p in (('pe p=.70', lambda E: pe.ZETA_1E4*(E/1e-4)**0.7, 0.7), ('fit p=%.3f'%ex, lambda E: amp*E**ex, ex)):
        # E_b: zeta(E_b) = K/c
        from scipy.optimize import brentq
        Eb = 10**brentq(lambda l: np.log(zf(10**l)) - np.log(K/c), -14, -3)
        print(f'c={c} {lab}: E_b = {Eb:.2e}, F = E_b/E_lin = {Eb/E_lin:.1f}, decades below 1e-6: {np.log10(1e-6/Eb):.2f}, A_b = {zf(Eb)/np.sqrt(wdot):.0f}')
print('A_lin', pe.ZETA_1E4*(E_lin/1e-4)**0.7/np.sqrt(wdot))
# p variations as in notebook (pivot at 1e-6)
zp = pe.ZETA_1E4*(1e-6/1e-4)**0.7
for p in (0.65, 0.70, 0.75, 0.86):
    Rl = K/(zp*(E_lin/1e-6)**p)
    for c in (2.3, 1.9):
        print(f'p={p} R_lin={Rl:.1f} c={c} F={(Rl/c)**(1/p):.1f}')

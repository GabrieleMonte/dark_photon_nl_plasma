"""Print the repository's own tables (read-only import of its modules)."""
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import numpy as np
import prerecomb_estimates as pe
import analysis as an

np.set_printoptions(linewidth=200, precision=4)
print('== background at Z_LIST ==')
for z in pe.Z_LIST:
    print(f'z={z:.0e}', ' '.join(f'{v:.4e}' for v in pe.background(z)))
print('== linear_table ==')
t = pe.linear_table()
for k, v in t.items():
    print(k, v)
print('== swept_table (f=0.6) ==')
t = pe.swept_table()
for k, v in t.items():
    print(k, v)
print('== compton_table (f=0.6) ==')
t = pe.compton_table()
for k, v in t.items():
    print(k, v)
f_inf = an.f_infinity(2)
print('f_inf', f_inf, 'a', an.zeta_power_law())
prof = an.detune_profile(2)
print('zeta_ref', prof['zeta_ref'], 'E', prof['E_DP'])
g = np.clip(prof['sweep']['P']*2*an.ZETA_REF_2D/prof['E_DP']**2, 0, None)
for x, gg, b, P, Pe in zip(prof['sweep']['x'], g, prof['sweep']['branch'], prof['sweep']['P'],
                           prof['sweep']['P_err']):
    print(f'x={x:+.3f} g={gg:.4f} {b} P={P:.3e} +- {Pe:.1e}')

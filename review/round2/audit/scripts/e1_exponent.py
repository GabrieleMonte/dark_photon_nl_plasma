"""Finding 7: linewidth-exponent variants, recomputed from data/tables via analysis.py copy."""
import sys
import numpy as np
sys.path.insert(0, '/tmp/claude-115361/s/359166081400/scratchpad/audit/rc/python')
import analysis as an

base = an.zeta_power_law()
print('2D fit:', base['labels'], base['E_DP'], base['zeta'], f"p = {base['exponent']:.3f} +- "
      f"{base['exponent_err']:.3f}")
# drift of Z1a over its last three quarters
run = an.load_run('Z1a')
T = run['t'][-1]
print('Z1a t_end', T, ' zeta by quarter:',
      [f'{an.linewidth(run, a*T, b*T):.3e}' for a, b in ((0.25, 0.5), (0.5, 0.75), (0.75, 1.0))])
zl = an.linewidth('Zlong')
print(f'Zlong (box 512) late half zeta = {zl:.3e}')
E = base['E_DP'].copy()
z = base['zeta'].copy()
z2 = z.copy()
z2[list(base['labels']).index('Z1a')] = zl
f2 = an.fit_power_law(E, z2)
print(f"with Zlong for the 1e-4 point: p = {f2['exponent']:.3f} +- {f2['exponent_err']:.3f}")
keep = np.array(base['labels']) != 'Z1a'
f3 = an.fit_power_law(E[keep], z[keep])
print(f"without a 1e-4 point: p = {f3['exponent']:.3f} +- {f3['exponent_err']:.3f}")
# from the power: P_ss ~ E^(2 - p)
P = np.array([an.late_power(l)[0] if isinstance(an.late_power(l), tuple) else an.late_power(l)
              for l in base['labels']])
fp = an.fit_power_law(E, P)
print(f"from the power: P = {P}, 2 - slope = {2 - fp['exponent']:.3f} +- {fp['exponent_err']:.3f}")
# 3D: two drives
import csv
rows = {r['label']: r for r in csv.DictReader(open(an.MANIFEST))}
lab3 = [l for l, r in rows.items() if r['ndim'] == '3' and float(r['wdot']) == 0
        and r['status'] == 'ok']
print('3D fixed runs:', [(l, rows[l]['E_DP'], rows[l]['T_end'], rows[l]['seed']) for l in lab3])
for l in lab3:
    r = an.load_run(l)
    lp = an.late_power(r)
    lp = lp[0] if isinstance(lp, tuple) else lp
    print(f'  {l}: E = {r["E_DP"]:g}, zeta = {an.linewidth(r):.3e}, P_late = {lp:.3e}, '
          f'max W0 = {r["W0"].max():.3f}')

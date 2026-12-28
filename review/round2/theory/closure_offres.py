"""Test of the closure off resonance on the repository's 2D detuning scan (hot branch):
gamma = P/(2 W0) against W0, and the implied |Delta_eff| from W0 = E^2/(4 (gamma^2 + D_eff^2))."""
import sys

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an

scan = an.detune_profile(2)
E, zr = scan['E_DP'], scan['zeta_ref']
q = float(an.closure_q(an.zeta_power_law()['exponent']))
hot = scan['hot']
i0 = int(np.flatnonzero(hot['x'] == 0)[0])
print(f'q = {q:.3f}; zeta_ref = {zr:.2e}')
print('   x      P/Ppk    W0       gamma/zr  |zeta_eff|/zr  |D_eff|/zr   gamma_closure/zr')
g0 = hot['P'][i0]/(2*hot['W0'][i0])
for x, P, W0 in zip(hot['x'], hot['P'], hot['W0']):
    gam = P/(2*W0)
    zeta_eff = E/(2*np.sqrt(W0))
    Deff2 = zeta_eff**2 - gam**2
    g_cl = g0*(W0/hot['W0'][i0])**q
    print(f'{x:+5.1f} {P/scan["P_linear_peak"]:8.3f} {W0:9.2e} {gam/zr:9.3f} {zeta_eff/zr:9.3f} '
          f'{np.sign(Deff2)*np.sqrt(abs(Deff2))/zr:9.3f} {g_cl/zr:12.3f}')

core = (np.abs(hot['x']) <= 1.5) & (hot['P'] > 0)
fit = np.polyfit(np.log(hot['W0'][core]), np.log(hot['P'][core]/(2*hot['W0'][core])), 1)
print(f'log-log slope of gamma against W0 over |x| <= 1.5 (hot): {fit[0]:.2f} (closure q = {q:.2f})')

# sheared rather than rigidly shifted line: enter at x_eff with x_eff + s gamma(x_eff) = on
def gamma_of(x):
    return brentq(lambda g: g*(g*g + x*x)**q - 1.0, 0.0, 1.0 + 1e-12, xtol=1e-15)

pred = an.ignition_prediction(2)
for on, tag in ((pred['on_forward'], 'forward'), (pred['on_reversed'], 'reversed')):
    xe = brentq(lambda x: x + pred['centre']*gamma_of(x)**1.0 - on, -10, 10)
    f = an.closure_deposit(q, xe) if tag == 'forward' else an.closure_deposit(q, -xe)
    print(f'{tag}: rigid x_on = {on - pred["centre"]:+.2f}; sheared (shift ~ gamma) x_eff = '
          f'{xe:+.2f} -> f = {f:.3f}')

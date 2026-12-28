"""
T1: linear undamped sweep against the closed form, and linear damped sweep against the
windowed Lorentzian. Independent reference: direct quadrature of
    E0(t) = -(i/2) E_DP int_0^t exp(-i phi(s)) ds,   phi = wdot (s^2/2 - s t_cross).
"""
import sys
import numpy as np
from scipy.special import fresnel

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
from zakharov import DrivenZakharov, HeatedZakharov


def analytic_E0(t, E_DP, wdot, t_cross):
    """Closed form with Fresnel integrals: int_0^t exp(-i wdot ((s-tc)^2 - tc^2)/2) ds."""
    a = np.sqrt(wdot/np.pi)
    S1, C1 = fresnel(a*(t - t_cross))
    S0, C0 = fresnel(a*(0 - t_cross))
    integral = ((C1 - C0) - 1j*(S1 - S0))/a*np.exp(0.5j*wdot*t_cross**2)
    return -0.5j*E_DP*integral


print('--- linear undamped sweep (1D, N=8, no noise) ---')
for E_DP, wdot, X, dt in ((1e-4, 1e-6, 2e-2, 1.0), (1e-4, 1e-6, 2e-2, 2.0), (1e-4, 1e-8, 2e-3, 2.0)):
    t_cross = X/wdot
    T_end = 2*t_cross
    m = DrivenZakharov(1, 8, 16.0, E_DP, wdot=wdot, t_cross=t_cross, use_gpu=False)
    out = m.run(T_end, dt, diag_every=max(1, int(T_end/dt/2000)))
    E0_ref = analytic_E0(out['t'], E_DP, wdot, t_cross)
    W0_ref = np.abs(E0_ref)**2
    Q_lin = np.pi*E_DP**2/(2*wdot)
    err = np.max(np.abs(out['W0'] - W0_ref))/Q_lin
    print(f'E={E_DP:g} wdot={wdot:g} X={X:g} dt={dt}: W0_end/Q_lin code={out["W0"][-1]/Q_lin:.6f} '
          f'ref={W0_ref[-1]/Q_lin:.6f}  Q_in_end/Q_lin={out["Q_in"][-1]/Q_lin:.6f} '
          f'max|W0-ref|/Q_lin={err:.2e} max budget/Q_lin={np.abs(out["budget_err"]).max()/Q_lin:.1e}'
          f' maxW0/Qlin={out["W0"].max()/Q_lin:.3f}')

print('--- linear damped sweep through k=0 collisional damping (HeatedZakharov nu_ei0) ---')
# gamma = nu_ei0/2 on k = 0; window -1.5 .. +3 zeta0 as Zcoll; noise off => strictly linear
zeta0 = 1.264e-3
for r in (1.0, 0.1):
    wdot = 1e-7
    gamma = r*zeta0
    t_cross, T_end = 1.5*zeta0/wdot, 4.5*zeta0/wdot
    m = HeatedZakharov(1, 8, 16.0, 3e-4, wdot=wdot, t_cross=t_cross, use_gpu=False,
                       nu_ei0=2*gamma)
    out = m.run(T_end, 1.0, diag_every=100)
    Q_lin = np.pi*9e-8/(2*wdot)
    lor = (np.arctan(3/r) + np.arctan(1.5/r))/np.pi
    print(f'gamma/zeta0={r}: f code={out["Q_in"][-1]/Q_lin:.4f}  windowed Lorentzian={lor:.4f} '
          f' Q_loss/Q_lin={out["Q_loss"][-1]/Q_lin:.4f} budget={out["budget_err"][-1]/Q_lin:.1e}')

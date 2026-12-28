"""
Linear tests of the swept drive in python/zakharov.py against closed-form results.

Workflow:
  T1  Undamped linear sweep (no sidebands, so the solver is exactly linear): the stored energy
      at the end of a finite window is the Fresnel integral
          W0(end)/Q_lin = |F(u_hi) - F(u_lo)|^2/2,  F(u) = C(u) - i S(u),
          u = Delta sqrt(1/(pi wdot)),
      and Q_in(end) = W0(end). Run on the windows of the production sweeps.
  T2  Damped linear sweep (uniform damping gamma = nu_ei0/2 through HeatedZakharov): the
      quasi-static deposit over a finite window is
          f = [atan(X_hi/gamma) + atan(-X_lo/gamma)]/pi,
      i.e. 1 only for X >> gamma. Run on the production window of Zh (-1.5..+3 |zeta0|) with
      gamma = 0.01, 0.1 and 1 |zeta0|, the settings of the runs Zcoll-*.
  T3  Static 1D soliton of the Zakharov system, E = a sech(kappa x) exp(i Omega t),
      nu = -|E|^2/(4 beta^2), kappa^2 = a^2/(24 beta^2), Omega = a^2/(16 beta^2): the shape and
      the frequency must be kept.

Units: x [lambda_De], t [1/omega_p], energies [W_*], detuning [omega_p], wdot [omega_p^2].
Output: pass/fail lines on stdout; raises RuntimeError at the end if a test failed.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.special import fresnel

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

from zakharov import DrivenZakharov, HeatedZakharov


# ---- configuration --------------------------------------------------
ZETA0 = 1.264e-3              # 2D |zeta| at E_DP = 3e-4 used by the Zh window [omega_p]
# (name, E_DP, wdot, X_lo, X_hi, dt): windows of production sweeps
SWEEPS = [('Z2d-w1e-7', 1e-4, 1e-7, -4e-3, 4e-3, 1.0),
          ('Zp', 1e-4, 1e-8, -2e-3, 2e-3, 1.0),
          ('Zh', 3e-4, 1e-8, -1.5*ZETA0, 3*ZETA0, 1.0),
          ('Zp at dt = 2', 1e-4, 1e-8, -2e-3, 2e-3, 2.0)]
GAMMAS_OVER_ZETA0 = (0.01, 0.1, 1.0)      # T2, as Zcoll-0.01, -0.1, -1
F_ZCOLL = {0.01: 0.542, 0.1: 0.597, 1.0: 0.711}   # measured f of the Zcoll runs (manifest)
TOL_T1 = 1e-6
TOL_T2 = 5e-3
TOL_T3 = 1e-2
A_SOLITON = 0.3               # soliton amplitude [sqrt(W_*)]

results = []


def report(name, ok, detail):
    print(f'  [{"PASS" if ok else "FAIL"}] {name}: {detail}', flush=True)
    results.append(ok)


def fresnel_fraction(wdot, X_lo, X_hi):
    """W0(end)/Q_lin of an undamped linear sweep from detuning X_lo to X_hi [omega_p]."""
    scale = np.sqrt(1/(np.pi*wdot))
    S_hi, C_hi = fresnel(X_hi*scale)
    S_lo, C_lo = fresnel(X_lo*scale)
    return 0.5*((C_hi - C_lo)**2 + (S_hi - S_lo)**2)


# ---- T1: undamped linear sweep ---------------------------------------
print('T1 undamped linear sweep against the Fresnel integral', flush=True)
for name, E_DP, wdot, X_lo, X_hi, dt in SWEEPS:
    t_cross, t_end = -X_lo/wdot, (X_hi - X_lo)/wdot
    model = DrivenZakharov(1, 8, 16.0, E_DP, wdot=wdot, t_cross=t_cross, use_gpu=False)
    out = model.run(t_end, dt, diag_every=1000)
    Q_lin = np.pi*E_DP**2/(2*wdot)
    f_num, f_W0 = out['Q_in'][-1]/Q_lin, out['W0'][-1]/Q_lin
    f_th = fresnel_fraction(wdot, X_lo, X_hi)
    report(f'T1 {name}', abs(f_W0/f_th - 1) < TOL_T1 and abs(f_num/f_th - 1) < 1e-3,
           f'W0(end)/Q_lin = {f_W0:.6f}, Q_in(end)/Q_lin = {f_num:.6f}, Fresnel {f_th:.6f} '
           f'(window {X_lo/np.sqrt(wdot):+.0f}..{X_hi/np.sqrt(wdot):+.0f} sqrt(wdot))')

# ---- T2: damped linear sweep ------------------------------------------
print('T2 damped linear sweep on the Zh window (-1.5..+3 |zeta0|)', flush=True)
E_DP, wdot, X_lo, X_hi = 3e-4, 1e-8, -1.5*ZETA0, 3*ZETA0
Q_lin = np.pi*E_DP**2/(2*wdot)
for ratio in GAMMAS_OVER_ZETA0:
    gamma = ratio*ZETA0
    model = HeatedZakharov(1, 8, 16.0, E_DP, wdot=wdot, t_cross=-X_lo/wdot, use_gpu=False,
                           nu_ei0=2*gamma)
    out = model.run((X_hi - X_lo)/wdot, 1.0, diag_every=1000)
    f_num = out['Q_in'][-1]/Q_lin
    f_th = (np.arctan(X_hi/gamma) + np.arctan(-X_lo/gamma))/np.pi
    report(f'T2 gamma = {ratio:g} |zeta0|', abs(f_num - f_th) < TOL_T2,
           f'f = {f_num:.4f}, truncated Lorentzian {f_th:.4f}; the turbulent run '
           f'Zcoll-{ratio:g} has f = {F_ZCOLL[ratio]:.3f}')

# ---- T3: static soliton -----------------------------------------------
print('T3 static 1D soliton', flush=True)
N, L, t_end, dt = 1024, 2048.0, 6000.0, 1.0
model = DrivenZakharov(1, N, L, 0.0, Gamma_c=0.0, nu_s=0.0, use_gpu=False)
beta2 = model.beta2
kappa = A_SOLITON/np.sqrt(24*beta2)                    # [1/lambda_De]
Omega = A_SOLITON**2/(16*beta2)                        # [omega_p]
x = (np.arange(N) - N//2)*model.dx
E0 = A_SOLITON/np.cosh(kappa*x)
model.E_hat[0] = model._fft(E0.astype(complex))
model.nu_hat = model._fft((-E0**2/(4*beta2)).astype(complex))

phases, ts = [], []
for i in range(int(round(t_end/dt))):
    model.step(dt)
    if (i + 1) % 50 == 0:
        E = model._ifft(model.E_hat)[0]
        phases.append(np.angle(E[N//2]))
        ts.append(model.t)
E = model._ifft(model.E_hat)[0]
# E = a sech exp(+i Omega t) solves i dE/dt = -(3/2) E'' + (1/2) nu E with nu < 0
Omega_num = np.polyfit(ts, np.unwrap(phases), 1)[0]
shape_err = np.max(np.abs(np.abs(E) - E0))/A_SOLITON
report('T3 soliton', abs(Omega_num/Omega - 1) < TOL_T3 and shape_err < TOL_T3,
       f'Omega = {Omega_num:.5e} (analytic {Omega:.5e}, {Omega_num/Omega - 1:+.2%}), '
       f'max shape error {shape_err:.1e} of the amplitude after Omega t = {Omega*t_end:.1f}')

print(f'{sum(results)}/{len(results)} passed', flush=True)
if not all(results):
    raise RuntimeError(f'{len(results) - sum(results)} linear test(s) failed')

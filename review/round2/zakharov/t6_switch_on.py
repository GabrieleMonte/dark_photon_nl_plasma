"""
T6: does the abrupt start of the sweep at the window edge (and the seed level) change f?
2D, N = 128, L = 256 (dx = 2), dt = 2, E_DP = 1e-3, wdot = 3e-7 (A = zeta/sqrt(wdot) = 6.0 with
zeta = 3.288e-3 from the fixed-resonance run Zstrong-fixed), window Delta = x0 zeta .. +2.5 zeta.

usage: t6_switch_on.py x0 mode Ws0 seed
  mode = abrupt     E0(0) = 0, as run_zakharov.py
  mode = adiabatic  E0(0) = E_DP/(2 Delta_start (1 - i wdot/Delta_start^2)), the response of a
                    sweep that started at -infinity (no switch-on beat)
"""
import sys
import time
import numpy as np

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
from zakharov import DrivenZakharov

x0, mode, Ws0, seed = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
E_DP, WDOT, ZETA, X1 = 1e-3, 3e-7, 3.288e-3, 2.5
N, L, DT = 128, 256.0, 2.0
D_start = x0*ZETA
t_cross = -D_start/WDOT
T_end = (X1 - x0)*ZETA/WDOT
Q_lin = np.pi*E_DP**2/(2*WDOT)

m = DrivenZakharov(2, N, L, E_DP, wdot=WDOT, t_cross=t_cross, use_gpu=False)
m.seed_noise(Ws0, seed=seed)
if mode == 'adiabatic':
    m.E_hat[0, 0, 0] = E_DP/(2*D_start*(1 - 1j*WDOT/D_start**2))
t0 = time.time()
out = m.run(T_end, DT, diag_every=20)
D = WDOT*(out['t'] - t_cross)
ign = np.argmax(out['nu_rms'] > 3e-3)
adi = E_DP**2/(4*D**2)
pre = D < -0.3*ZETA
print(f'x0 = {x0:+.1f} {mode:9s} Ws0 = {Ws0:.0e} seed {seed}: f = {out["Q_in"][-1]/Q_lin:.3f}, '
      f'Q_loss/Q_lin = {out["Q_loss"][-1]/Q_lin:.3f}, max W0/Q_lin = {out["W0"].max()/Q_lin:.3f}, '
      f'ignition (nu_rms > 3e-3) at Delta = {D[ign]/ZETA:+.2f} zeta, '
      f'max W0/adiabatic for Delta < -0.3 zeta = {(out["W0"][pre]/adi[pre]).max():.2f}, '
      f'budget/Q_in = {out["budget_err"][-1]/out["Q_in"][-1]:+.1e}, P_end/P_mean = '
      f'{out["P_in"][-len(D)//20:].mean()/(out["Q_in"][-1]/out["t"][-1]):+.2f}  '
      f'[{time.time()-t0:.0f} s]', flush=True)
np.savez(f'/tmp/claude-115361/s/359166081400/scratchpad/zakharov/t6_x{x0:+.1f}_{mode}_Ws{Ws0:.0e}_s{seed}.npz',
         D=D, **out)

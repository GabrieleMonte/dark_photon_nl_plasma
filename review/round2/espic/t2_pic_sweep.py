"""The repository's ESPIC2D (unmodified espic.py on the CPU shim) in a fast linear sweep:
Q_in against Q_lin and against the independent uniform-mode port started from the same
mean velocities. Thin box (Ny = 4, fields 1D) to keep it cheap.
"""
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/tmp/claude-115361/s/359166081400/scratchpad/espic/shim')
sys.path.insert(1, '/tmp/claude-115361/s/359166081400/scratchpad/espic')
import numpy as np
from espic import ESPIC2D
from t1_ode import sweep

E_DP, wdot, t_cross, T_end, dt = 3e-3, 4e-4, 750.0, 1500.0, 0.1
N, Ny, ppc = 64, 4, 256
Qlin = np.pi*E_DP**2/(2*wdot)
pic = ESPIC2D(N, float(N), ppc, E_DP, wdot=wdot, t_cross=t_cross, dt=dt, seed=3, Ny=Ny)
ue0, ui0 = pic.u_mean['e'][0], pic.u_mean['i'][0]
t0 = time.perf_counter()
out = pic.run(T_end, diag_every=10)
print(f'wall {time.perf_counter() - t0:.0f} s; Omega_res = {pic.Omega_res:.7f}')
t = np.array(out['t']); Q = np.array(out['Q_in']); W = np.array(out['W0'])
to, Qo, Wo = sweep(E_DP, wdot, t_cross, T_end, dt, pic.Omega_res, ue0, ui0, 15000)
Qo_i = np.interp(t, to, Qo)
print(f'Q_lin = {Qlin:.5f} W_*; initial mean u_e = {ue0:+.2e}')
for tt in (700, 750, 800, 900, 1100, 1300, 1490):
    i = np.searchsorted(t, tt)
    print(f'  t = {tt:5d}: PIC Q_in/Q_lin = {Q[i]/Qlin:.4f}   port = {Qo_i[i]/Qlin:.4f}   PIC W0/Q_lin = {W[i]/Qlin:.4f}'
          f'   U_grid = {out["U_grid"][i]:.2e}  K_e = {out["K_e"][i]:.4f}  budget = {out["budget_err"][i]:+.1e}')
late = t > 1300
print(f'mean over t > 1300: PIC {Q[late].mean()/Qlin:.4f}, port {Qo_i[late].mean()/Qlin:.4f}; '
      f'max |PIC - port|/Q_lin over the run = {np.abs(Q - Qo_i).max()/Qlin:.4f}')

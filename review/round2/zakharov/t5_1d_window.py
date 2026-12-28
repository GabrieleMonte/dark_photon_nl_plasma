"""
T5: is the 1D swept deposit finished at the end of the production window (+4e-3 = +6.9 zeta)?
Repeat Z2d-1D-w1e-8 (1D, N = 512, L = 1024, E_DP = 1e-4, wdot = 1e-8, seed 0, Ws0 = 1e-12)
with the window extended from [-4e-3, +4e-3] to [-2e-3, +1.0e-2].
"""
import sys
import time
import numpy as np

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
from zakharov import DrivenZakharov

E_DP, WDOT = 1e-4, 1e-8
D_START, D_END = float(sys.argv[4]) if len(sys.argv) > 4 else -2e-3, float(sys.argv[1]) if len(sys.argv) > 1 else 1.0e-2
DT = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0
t_cross = -D_START/WDOT
T_end = (D_END - D_START)/WDOT
Q_lin = np.pi*E_DP**2/(2*WDOT)

m = DrivenZakharov(1, 512, 1024.0, E_DP, wdot=WDOT, t_cross=t_cross, use_gpu=False)
SEED = int(sys.argv[3]) if len(sys.argv) > 3 else 0
m.seed_noise(1e-12, seed=SEED)
t0 = time.time()
out = m.run(T_end, DT, diag_every=100)
print(f'done in {time.time()-t0:.0f} s; budget_err/Q_in = {out["budget_err"][-1]/out["Q_in"][-1]:.1e}')
D = WDOT*(out['t'] - t_cross)
np.savez(f'/tmp/claude-115361/s/359166081400/scratchpad/zakharov/t5_1d_dt{DT:g}_s{SEED}_end{D_END:g}.npz', **out)
zeta = 5.811e-4
for De in np.arange(-1e-3, D_END + 1e-9, 1e-3):
    i = np.argmin(np.abs(D - De))
    print(f'Delta = {De:+.1e} ({De/zeta:+6.2f} zeta_1D): f = Q_in/Q_lin = {out["Q_in"][i]/Q_lin:.4f}, '
          f'Q_loss/Q_lin = {out["Q_loss"][i]/Q_lin:.4f}, W0 = {out["W0"][i]:.2e}, '
          f'Ws = {out["Ws"][i]:.2e}, nu_rms = {out["nu_rms"][i]:.2e}')

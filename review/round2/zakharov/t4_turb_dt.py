"""
T4: (a) dissipation spectrum of a turbulent state (is the collapse resolved at dx = 2?),
    (b) deterministic short-time dt convergence from that state: the same turbulent initial
        state advanced over T_BRANCH with dt = 2, 1, 0.5, 0.25, 0.125 (reference 0.0625).
2D, N = 128, L = 256 (dx = 2), E_DP = 1e-3 at fixed resonance (as validation V3).
"""
import sys
import time
import numpy as np

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
from zakharov import DrivenZakharov

OUT = '/tmp/claude-115361/s/359166081400/scratchpad/zakharov/'
N, L, E_DP = 128, 256.0, 1e-3
T_SPIN, T_BRANCH = 6000.0, 400.0

m = DrivenZakharov(2, N, L, E_DP, use_gpu=False)
m.seed_noise(1e-8, seed=2)
t0 = time.time()
# spin-up at dt = 0.5, accumulating the dissipation spectrum over the last 2000
kbins = np.linspace(0, 1.6, 33)
diss_k = np.zeros(len(kbins) - 1)
ener_k = np.zeros(len(kbins) - 1)
nacc = 0
nsteps = int(T_SPIN/0.5)
ib = np.digitize(m.kmag.ravel(), kbins) - 1
Imax = 0.0
for i in range(nsteps):
    m.step(0.5)
    if i*0.5 >= T_SPIN - 3000 and i % 4 == 0:
        spec = (np.abs(m.E_hat)**2).sum(axis=0)
        d = (2*m.Gamma_k*spec).ravel()
        ok = (ib >= 0) & (ib < len(diss_k))
        diss_k += np.bincount(ib[ok], weights=d[ok], minlength=len(diss_k))
        ener_k += np.bincount(ib[ok], weights=spec.ravel()[ok], minlength=len(diss_k))
        nacc += 1
        if i % 40 == 0:
            E = m._ifft(m.E_hat)
            Imax = max(Imax, float((np.abs(E)**2).sum(axis=0).max()))
print(f'spin-up done in {time.time()-t0:.0f} s; W0 = {m.mode_energies()[0]:.3e}, '
      f'Ws = {m.mode_energies()[1]:.3e}, nu_rms = {m.nu_rms():.3e}, max |E|^2 seen = {Imax:.3f}')
diss_k /= nacc
ener_k /= nacc
tot = diss_k.sum()
print('dissipation spectrum (fraction of P_loss per k bin), k_mask = %.3f' % (2/3*m.kmax))
cum = 0
for j in range(len(diss_k)):
    cum += diss_k[j]/tot
    if diss_k[j]/tot > 1e-6:
        print(f'  k = {kbins[j]:.2f}-{kbins[j+1]:.2f}: {diss_k[j]/tot:.4f}  cum {cum:.4f}  '
              f'energy frac {ener_k[j]/ener_k.sum():.2e}')
kc = 0.5*(kbins[1:] + kbins[:-1])
print(f'dissipation-weighted <k> = {(kc*diss_k).sum()/tot:.3f}; fraction at k > 0.698 '
      f'(mask of dx = 3): {diss_k[kc > 0.698].sum()/tot:.4f}; at k > 1.0: '
      f'{diss_k[kc > 1.0].sum()/tot:.5f}')
m.save_state(OUT + 't4_hot.npz')

# (b) branch
res = {}
for dt in (0.0625, 2.0, 1.0, 0.5, 0.25, 0.125):
    b = DrivenZakharov(2, N, L, E_DP, use_gpu=False)
    b.load_state(OUT + 't4_hot.npz')
    b.t = 0.0
    b.Q_in = b.Q_loss = 0.0
    out = b.run(T_BRANCH, dt, diag_every=int(round(20/dt)))
    res[dt] = (out, b.E_hat.copy())
    print(f'dt = {dt}: done ({time.time()-t0:.0f} s)', flush=True)
ref, E_ref = res[0.0625]
print(f'reference over T = {T_BRANCH}: Q_in = {ref["Q_in"][-1]:.6e}, Q_loss = {ref["Q_loss"][-1]:.6e}, '
      f'W_end = {ref["W0"][-1]+ref["Ws"][-1]:.6e}')
for dt in (2.0, 1.0, 0.5, 0.25, 0.125):
    out, E = res[dt]
    for T in (100.0, 200.0, 400.0):
        j = np.argmin(np.abs(out['t'] - T))
        jr = np.argmin(np.abs(ref['t'] - T))
        print(f'  dt = {dt:5.3f} T = {T:5.0f}: Q_in err = {out["Q_in"][j]/ref["Q_in"][jr]-1:+.2e}, '
              f'Q_loss err = {out["Q_loss"][j]/ref["Q_loss"][jr]-1:+.2e}, '
              f'W0 err = {out["W0"][j]/ref["W0"][jr]-1:+.2e}, '
              f'budget/Q_loss = {out["budget_err"][j]/out["Q_loss"][j]:+.2e}')
    print(f'  dt = {dt:5.3f}: state rel err at T_end = '
          f'{np.linalg.norm(E - E_ref)/np.linalg.norm(E_ref):.2e}')

"""Noise-subtracted ion-density power by integer mode shell in the P1-fixed snapshots."""
import numpy as np
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/snaps/'
z = np.load(R + 'snaps_espic_2d.npz', allow_pickle=True)
nu, t = z['nu'].astype(float), z['t']
n = nu.shape[-1]
m1 = np.fft.fftfreq(n, d=1.0/n)
mx, my = np.meshgrid(m1, m1, indexing='ij')
m = np.hypot(mx, my)
pk = [np.abs(np.fft.fft2(a))**2/n**4 for a in nu]
shells = [(0.5, 1.5), (1.5, 2.5), (2.5, 3.5), (3.5, 5.5), (5.5, 8.5), (8.5, 12.5), (12.5, 20.5), (20.5, 40.5)]
kmin = 2*np.pi/512
print('shell |m|, k range, modes | noise frame power | (frame - noise) power for t = 15000, 29700 ; cumulative share')
for j in (3, 4):
    sig = pk[j] - pk[0]
    tot = sig[(m > 0.5) & (m <= 20.5)].sum()
    print(f'frame t = {t[j]:.0f}: noise-subtracted rms for |m| <= 20 (k < 0.25) = {np.sqrt(tot):.3e}')
    cum = 0.0
    for lo, hi in shells:
        s = (m > lo) & (m <= hi)
        cum += sig[s].sum()
        print(f'   |m| in ({lo},{hi}] k = {lo*kmin:.3f}-{hi*kmin:.3f}  modes {s.sum():4d}  noise {pk[0][s].sum():.2e}  '
              f'signal {sig[s].sum():+.2e}  S/N {sig[s].sum()/pk[0][s].sum():6.1f}  cumulative share {cum/tot:.2f}')

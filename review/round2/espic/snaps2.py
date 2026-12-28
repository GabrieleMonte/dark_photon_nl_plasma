"""Ion-density power at long wavelengths in the P1-fixed snapshots: turbulence vs shot noise."""
import numpy as np
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/snaps/'
z = np.load(R + 'snaps_espic_2d.npz', allow_pickle=True)
nu, E2, t, stage = z['nu'].astype(float), z['E2'].astype(float), z['t'], z['stage']
n = nu.shape[-1]; dxs = float(z['dx_snap'])
k1 = 2*np.pi*np.fft.fftfreq(n, d=dxs)
kx, ky = np.meshgrid(k1, k1, indexing='ij')
k = np.hypot(kx, ky)
bands = [(0, 0.03), (0.03, 0.06), (0.06, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 0.6)]
N_part = 256*512*512
print('per-mode uncorrelated-particle noise 1/N_part =', 1/N_part, '(x ~4 for the strided, unaveraged snapshot)')
print('frame  t  stage | band rms of nu (sqrt of summed |nu_k|^2) and mean power per mode in units of 1/N_part')
ref = None
for j in range(len(t)):
    pk = np.abs(np.fft.fft2(nu[j]))**2/n**4      # |nu_k|^2 per mode (amplitude^2)
    row = []
    for lo, hi in bands:
        m = (k > lo) & (k <= hi)
        row.append((np.sqrt(pk[m].sum()), pk[m].mean()*N_part, m.sum()))
    if ref is None:
        ref = row
    print(f'{j} {t[j]:8.0f} {stage[j]:22s} total rms {nu[j].std():.4f}')
    print('      ' + '  '.join(f'[{lo:g},{hi:g}]: rms {r[0]:.2e} P/noise {r[1]:.2f} (x{r[1]/ref[i][1]:.2f} of frame 0)'
                               for i, ((lo, hi), r) in enumerate(zip(bands, row))))
# field energy |E|^2: where is it in k (envelope scale)?
print('E2 snapshots: mean, max, and fraction of the variance of E2 in bands of k')
for j in range(len(t)):
    a = E2[j]
    pk = np.abs(np.fft.fft2(a - a.mean()))**2
    tot = pk.sum()
    print(f'{j} {t[j]:8.0f} mean {a.mean():.3e} max {a.max():.3e} max/mean {a.max()/a.mean():.0f}  '
          + '  '.join(f'[{lo:g},{hi:g}]: {pk[(k > lo) & (k <= hi)].sum()/tot:.2f}' for lo, hi in bands))

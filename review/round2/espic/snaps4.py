import numpy as np
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/snaps/'
z = np.load(R + 'snaps_zakharov_2d.npz', allow_pickle=True)
print({k: (z[k].shape if z[k].ndim else z[k].item()) for k in z.files})
nu, t, stage = z['nu'].astype(float), z['t'], z['stage']
L = float(z['L']); n = nu.shape[-1]
m1 = np.fft.fftfreq(n, d=1.0/n)
mx, my = np.meshgrid(m1, m1, indexing='ij')
k = np.hypot(mx, my)*2*np.pi/L
bands = [(0, 0.018), (0.018, 0.031), (0.031, 0.043), (0.043, 0.067), (0.067, 0.104), (0.104, 0.153), (0.153, 0.252), (0.252, 0.5)]
for j in range(len(t)):
    pk = np.abs(np.fft.fft2(nu[j]))**2/n**4
    tot = pk[k > 0].sum()
    print(f'{t[j]:9.0f} {stage[j]:22s} rms {np.sqrt(tot):.3e}  share by k band: '
          + ' '.join(f'{pk[(k > lo) & (k <= hi)].sum()/tot:.2f}' for lo, hi in bands))
print('bands:', bands, ' k_min =', 2*np.pi/L)

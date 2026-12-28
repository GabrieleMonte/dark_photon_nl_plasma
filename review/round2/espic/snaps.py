import numpy as np
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/snaps/'
z = np.load(R + 'snaps_espic_2d.npz', allow_pickle=True)
for k in z.files:
    a = z[k]
    print(k, a.shape, a.dtype, (a if a.ndim == 0 or a.size < 12 else (float(a.min()), float(a.max()))))

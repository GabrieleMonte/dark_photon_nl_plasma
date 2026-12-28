import numpy as np
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/fdist/'
for lab in ('P1-age', 'H3', 'H3-cool'):
    z = np.load(R + f'fdist_{lab}.npz', allow_pickle=True)
    print('=====', lab)
    for k in z.files:
        a = z[k]
        if a.ndim == 0 or a.size <= 8:
            print(f'  {k}: {a}')
        else:
            print(f'  {k}: shape {a.shape} dtype {a.dtype} min {a.min():.4g} max {a.max():.4g}')

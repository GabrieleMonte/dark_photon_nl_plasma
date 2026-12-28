import json, numpy as np
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/validation/'
v = json.load(open(R + 'espic_validation.json'))
def show(d, ind=0, maxlist=6):
    for k, x in d.items():
        if isinstance(x, dict):
            print(' '*ind + f'{k}:')
            show(x, ind + 2)
        elif isinstance(x, list):
            if len(x) and isinstance(x[0], dict):
                for j, y in enumerate(x):
                    print(' '*ind + f'{k}[{j}]:')
                    show(y, ind + 2)
            elif len(x) > maxlist:
                a = np.array(x, dtype=float) if not isinstance(x[0], (list, str)) else None
                if a is not None:
                    print(' '*ind + f'{k}: list[{len(x)}] first {a[0]:.4g} last {a[-1]:.4g} min {a.min():.4g} max {a.max():.4g}')
                else:
                    print(' '*ind + f'{k}: list[{len(x)}]')
            else:
                print(' '*ind + f'{k}: {x}')
        else:
            print(' '*ind + f'{k}: {x}')
show(v)
print('================ NUMERICS')
n = json.load(open(R + 'espic_numerics.json'))
show(n)

"""Finding 5: peak OTSI growth rate of longitudinal against transverse sidebands of a k = 0
pump, with ion inertia: (W^2 + 2i Gs W - ws^2)(W^2 - d^2) = (mu/4) k^2 W0 d, d = a k^2,
a = 3/2 (Langmuir) or 1/(2 theta) (transverse, theta = T/m_e c^2)."""
import numpy as np

mu, beta2, nu_s = 1/1836.15267, 4.0, 0.5


def peak(W0, a):
    ks = np.logspace(-6, 0, 6001)
    best = (0, 0)
    for k in ks:
        d = a*k**2
        ws = np.sqrt(mu*beta2)*k
        poly = np.polymul([1, 2j*nu_s*ws, -ws**2], [1, 0, -d**2])
        poly[-1] -= 0.25*mu*k**2*W0*d
        g = np.roots(poly).imag.max()
        if g > best[0]:
            best = (g, k)
    return best


print('c/(sqrt3 v_th):', [1/np.sqrt(3*th) for th in (4.6e-4, 1.4e-6)])
for W0 in (1e-4, 1e-3, 1e-2):
    gL, kL = peak(W0, 1.5)
    out = [f'W0 = {W0:g}: Langmuir gamma = {gL:.3e} at k = {kL:.3e} (static limit W0/32 = '
           f'{W0/32:.3e})']
    for th in (4.6e-4, 1.4e-6):
        gT, kT = peak(W0, 0.5/th)
        out.append(f'theta = {th:g}: transverse gamma = {gT:.3e} at k = {kT:.3e}; ratio of '
                   f'rates {gT/gL:.3f}, of wavelengths {kL/kT:.0f}')
    print('\n   '.join(out))

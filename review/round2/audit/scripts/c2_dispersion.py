"""Own solution of the sideband dispersion relation of the driven, detuned pump:
(W^2 + 2i G_s W - w_s^2)((W + i G_L)^2 - d^2) = (mu/4) k^2 |E0|^2 d cos^2,  d = 1.5 k^2 - Delta,
|E0|^2 = E_DP^2/(4 Delta^2); growth rate = max Im(W)."""
import numpy as np

mu, beta2, nu_s = 1/1836.15267, 4.0, 0.5
E, ZR = 1e-4, 6.9e-4
print('infinite-plasma threshold (E/8)^(2/3)/zeta_ref =', (E/8)**(2/3)/ZR)


def rate(x, L, m):
    D = x*ZR
    k = 2*np.pi*m/L
    d = 1.5*k**2 - D
    E02 = E**2/(4*D**2)
    ws = np.sqrt(mu*beta2)*k
    Gs = nu_s*ws
    # (W^2 + 2i Gs W - ws^2)(W^2 - d^2) - (mu/4) k^2 E02 d = 0
    p1 = np.array([1, 2j*Gs, -ws**2])
    p2 = np.array([1, 0, -d**2])
    poly = np.polymul(p1, p2)
    poly[-1] -= 0.25*mu*k**2*E02*d
    return np.roots(poly).imag.max()


for x, L in ((-0.72, 512), (-0.72, 1024), (-0.65, 512), (-0.55, 512), (-0.40, 512)):
    print(f'x = {x}, L = {L}: ' + ', '.join(f'm={m}: {1e5*rate(x, L, m):+.2f}' for m in (1, 2, 3))
          + '  [1e-5 omega_p]')
for L in (512, 1024, 1e9):
    xs = np.linspace(-0.9, -0.5, 4001)
    r = np.array([max(rate(x, L, m) for m in range(1, 4)) if L < 1e8 else 0 for x in xs])
    if L < 1e8:
        print(f'L = {L}: m<=3 goes unstable at x = {xs[np.flatnonzero(r > 0)[0]]:.3f}')

"""
T2: independent re-implementation of the driven Zakharov system, integrated with DOP853 at
tight tolerance, against zakharov.DrivenZakharov.step at decreasing dt (2D, N = 16).

The reference is written from the equations, not from the code:
    i dE/dt = -(3/2) lap E + (1/2) P_L(nu E) + (1/2) E_DP exp(-i phi) e_x - i Gamma(k) E
    nu'' + 2 Gamma_s nu' - mu beta^2 lap nu = (mu/4) lap |E|^2
Products are evaluated as exact truncated convolutions on a 3/2... (here 2x) padded grid, so the
comparison also tests that the code's 2/3 masking is alias-free (Galerkin truncation).
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
from zakharov import DrivenZakharov

N, L = 16, 80.0
MU, TI, GC, KC, NUS = 0.01, 0.5, 4.0, 0.25, 0.3
E_DP, DELTA0, WDOT, TC = 0.05, 0.01, 1e-3, 30.0
T_END = 60.0
M = 2*N                                    # padded grid for exact products

beta2 = 1 + 3*TI
m1 = np.fft.fftfreq(N, 1/N).astype(int)    # integer mode numbers
kx, ky = np.meshgrid(2*np.pi*m1/L, 2*np.pi*m1/L, indexing='ij')
k2 = kx**2 + ky**2
kk = np.sqrt(k2)
band = (np.abs(kx) <= (2/3)*np.pi*N/L) & (np.abs(ky) <= (2/3)*np.pi*N/L)
Gam = np.where(kk > KC, GC*(k2 - KC**2), 0.0)
ws = np.sqrt(MU*beta2)*kk


def pad(a):
    """Embed N x N Fourier coefficients (mean-normalised) in an M x M array."""
    out = np.zeros(a.shape[:-2] + (M, M), dtype=complex)
    idx = m1 % M
    out[..., idx[:, None], idx[None, :]] = a
    return out


def unpad(a):
    idx = m1 % M
    return a[..., idx[:, None], idx[None, :]]


def phase(t):
    return DELTA0*t + WDOT*(0.5*t**2 - t*TC)


def rhs(t, y):
    n = N*N
    Ex = (y[0:n] + 1j*y[n:2*n]).reshape(N, N)
    Ey = (y[2*n:3*n] + 1j*y[3*n:4*n]).reshape(N, N)
    nu = (y[4*n:5*n] + 1j*y[5*n:6*n]).reshape(N, N)
    u = (y[6*n:7*n] + 1j*y[7*n:8*n]).reshape(N, N)

    # real-space fields on the padded grid (coefficients are spatial means => ifft2 * M^2)
    ex = np.fft.ifft2(pad(Ex))*M*M
    ey = np.fft.ifft2(pad(Ey))*M*M
    nr = (np.fft.ifft2(pad(nu))*M*M).real
    Vx = unpad(np.fft.fft2(nr*ex)/(M*M))*band
    Vy = unpad(np.fft.fft2(nr*ey)/(M*M))*band
    I = unpad(np.fft.fft2(np.abs(ex)**2 + np.abs(ey)**2)/(M*M))*band

    # longitudinal projection for k != 0, the k = 0 vector kept
    with np.errstate(invalid='ignore', divide='ignore'):
        div = np.where(k2 > 0, (kx*Vx + ky*Vy)/k2, 0.0)
    Px, Py = kx*div, ky*div
    Px[0, 0], Py[0, 0] = Vx[0, 0], Vy[0, 0]

    dEx = -1j*(1.5*k2*Ex + 0.5*Px) - Gam*Ex
    dEy = -1j*(1.5*k2*Ey + 0.5*Py) - Gam*Ey
    dEx[0, 0] += -0.5j*E_DP*np.exp(-1j*phase(t))
    dnu = u
    du = -2*NUS*ws*u - MU*beta2*k2*nu - 0.25*MU*k2*I
    parts = []
    for a in (dEx, dEy, dnu, du):
        parts += [a.real.ravel(), a.imag.ravel()]
    return np.concatenate(parts)


def initial_state(model):
    rng = np.random.default_rng(7)
    model.E_hat[0, 0, 0] = 0.3
    model.E_hat[1, 0, 0] = 0.1j                    # transverse uniform component as well
    amp = (rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N)))*band*(kk > 0)*(kk < 0.45)
    amp *= 0.15/np.sqrt((np.abs(amp)**2).sum())
    model.E_hat += model.khat*amp[None]
    # a real density perturbation and velocity
    nu_r = 0.05*rng.normal(size=(N, N))
    nu_h = np.fft.fft2(nu_r)/(N*N)*band*(kk > 0)*(kk < 0.3)
    model.nu_hat = np.fft.fft2((np.fft.ifft2(nu_h)*N*N).real)/(N*N)
    u_r = 0.002*rng.normal(size=(N, N))
    u_h = np.fft.fft2(u_r)/(N*N)*band*(kk > 0)*(kk < 0.3)
    model.u_hat = np.fft.fft2((np.fft.ifft2(u_h)*N*N).real)/(N*N)


def pack(model):
    parts = []
    for a in (model.E_hat[0], model.E_hat[1], model.nu_hat, model.u_hat):
        parts += [a.real.ravel(), a.imag.ravel()]
    return np.concatenate(parts)


def new_model():
    m = DrivenZakharov(2, N, L, E_DP, mu=MU, Ti_over_Te=TI, Gamma_c=GC, k_c=KC, nu_s=NUS,
                       Delta0=DELTA0, wdot=WDOT, t_cross=TC, use_gpu=False)
    initial_state(m)
    return m


m0 = new_model()
y0 = pack(m0)
print('initial: W0 =', (np.abs(m0.E_hat[:, 0, 0])**2).sum(), ' Ws =',
      (np.abs(m0.E_hat)**2).sum() - (np.abs(m0.E_hat[:, 0, 0])**2).sum(),
      ' nu_rms =', m0.nu_rms())
sol = solve_ivp(rhs, (0, T_END), y0, method='DOP853', rtol=1e-12, atol=1e-15)
y_ref = sol.y[:, -1]
print('reference: nfev =', sol.nfev, ' |y_ref| =', np.linalg.norm(y_ref),
      ' change |y_ref - y0| =', np.linalg.norm(y_ref - y0))

prev = None
for dt in (2.0, 1.0, 0.5, 0.25, 0.125):
    m = new_model()
    for _ in range(int(round(T_END/dt))):
        m.step(dt)
    y = pack(m)
    n = N*N
    errE = np.linalg.norm(y[:4*n] - y_ref[:4*n])/np.linalg.norm(y_ref[:4*n])
    errn = np.linalg.norm(y[4*n:6*n] - y_ref[4*n:6*n])/np.linalg.norm(y_ref[4*n:6*n])
    erru = np.linalg.norm(y[6*n:] - y_ref[6*n:])/np.linalg.norm(y_ref[6*n:])
    order = '' if prev is None else f'  order(E) = {np.log2(prev/errE):.2f}'
    print(f'dt = {dt:5.3f}: rel err E = {errE:.3e}, nu = {errn:.3e}, u = {erru:.3e}{order}')
    prev = errE

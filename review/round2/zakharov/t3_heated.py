"""
T3: HeatedZakharov against an independent ODE in which theta is a continuous state variable:
    C dtheta/dt = P_loss - C nu_r (theta - 1),  P_loss = 2 sum_k Gamma(k; theta) |E_k|^2
with the documented theta scalings (dispersion 1.5 theta k^2, Landau damping in k^2 theta,
c_s^2 ~ theta, collisions theta^-3/2, downshift rel_shift (theta - 1) of every Langmuir mode).
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
from zakharov import HeatedZakharov

N, L = 16, 80.0
MU, TI, GC, KC, NUS = 0.01, 0.5, 4.0, 0.25, 0.3
E_DP, DELTA0, WDOT, TC = 0.05, 0.01, 1e-3, 30.0
C_HEAT, NU_R, NU_EI0, REL = 0.5, 0.02, 0.01, 0.02
T_END = 60.0
M = 2*N

beta2 = 1 + 3*TI
m1 = np.fft.fftfreq(N, 1/N).astype(int)
kx, ky = np.meshgrid(2*np.pi*m1/L, 2*np.pi*m1/L, indexing='ij')
k2 = kx**2 + ky**2
kk = np.sqrt(k2)
band = (np.abs(kx) <= (2/3)*np.pi*N/L) & (np.abs(ky) <= (2/3)*np.pi*N/L)
idx = m1 % M


def pad(a):
    out = np.zeros((M, M), dtype=complex)
    out[idx[:, None], idx[None, :]] = a
    return out


def unpad(a):
    return a[idx[:, None], idx[None, :]]


def phase(t):
    return DELTA0*t + WDOT*(0.5*t**2 - t*TC)


def rhs(t, y):
    n = N*N
    Ex = (y[0:n] + 1j*y[n:2*n]).reshape(N, N)
    Ey = (y[2*n:3*n] + 1j*y[3*n:4*n]).reshape(N, N)
    nu = (y[4*n:5*n] + 1j*y[5*n:6*n]).reshape(N, N)
    u = (y[6*n:7*n] + 1j*y[7*n:8*n]).reshape(N, N)
    theta = y[8*n]

    Gam = np.where(theta*k2 > KC**2, GC*(theta*k2 - KC**2), 0.0) + 0.5*NU_EI0*theta**-1.5
    cs2 = MU*beta2*theta
    ws = np.sqrt(cs2)*kk
    freq = 1.5*theta*k2 - REL*(theta - 1)          # Langmuir frequency offset from omega_p

    ex = np.fft.ifft2(pad(Ex))*M*M
    ey = np.fft.ifft2(pad(Ey))*M*M
    nr = (np.fft.ifft2(pad(nu))*M*M).real
    Vx = unpad(np.fft.fft2(nr*ex)/(M*M))*band
    Vy = unpad(np.fft.fft2(nr*ey)/(M*M))*band
    I = unpad(np.fft.fft2(np.abs(ex)**2 + np.abs(ey)**2)/(M*M))*band
    with np.errstate(invalid='ignore', divide='ignore'):
        div = np.where(k2 > 0, (kx*Vx + ky*Vy)/k2, 0.0)
    Px, Py = kx*div, ky*div
    Px[0, 0], Py[0, 0] = Vx[0, 0], Vy[0, 0]

    dEx = -1j*(freq*Ex + 0.5*Px) - Gam*Ex
    dEy = -1j*(freq*Ey + 0.5*Py) - Gam*Ey
    dEx[0, 0] += -0.5j*E_DP*np.exp(-1j*phase(t))
    dnu = u
    du = -2*NUS*ws*u - cs2*k2*nu - 0.25*MU*k2*I
    P_loss = 2*(Gam*(np.abs(Ex)**2 + np.abs(Ey)**2)).sum()
    dtheta = P_loss/C_HEAT - NU_R*(theta - 1)
    parts = []
    for a in (dEx, dEy, dnu, du):
        parts += [a.real.ravel(), a.imag.ravel()]
    return np.concatenate(parts + [[dtheta, P_loss, C_HEAT*NU_R*(theta - 1)]])


def new_model(theta_tol):
    m = HeatedZakharov(2, N, L, E_DP, mu=MU, Ti_over_Te=TI, Gamma_c=GC, k_c=KC, nu_s=NUS,
                       Delta0=DELTA0, wdot=WDOT, t_cross=TC, use_gpu=False,
                       heat_capacity=C_HEAT, relax_rate=NU_R, nu_ei0=NU_EI0, rel_shift=REL,
                       theta_tol=theta_tol)
    rng = np.random.default_rng(7)
    m.E_hat[0, 0, 0] = 0.3
    m.E_hat[1, 0, 0] = 0.1j
    amp = (rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N)))*band*(kk > 0)*(kk < 0.45)
    amp *= 0.15/np.sqrt((np.abs(amp)**2).sum())
    m.E_hat += m.khat*amp[None]
    nu_r = 0.05*rng.normal(size=(N, N))
    nu_h = np.fft.fft2(nu_r)/(N*N)*band*(kk > 0)*(kk < 0.3)
    m.nu_hat = np.fft.fft2((np.fft.ifft2(nu_h)*N*N).real)/(N*N)
    return m


def pack(m):
    parts = []
    for a in (m.E_hat[0], m.E_hat[1], m.nu_hat, m.u_hat):
        parts += [a.real.ravel(), a.imag.ravel()]
    return np.concatenate(parts)


m0 = new_model(0.0)
y0 = np.concatenate([pack(m0), [1.0, 0.0, 0.0]])
sol = solve_ivp(rhs, (0, T_END), y0, method='DOP853', rtol=1e-12, atol=1e-15)
y_ref = sol.y[:, -1]
n = N*N
print(f'reference: theta_end = {y_ref[8*n]:.6f}, Q_loss = {y_ref[8*n+1]:.6f}, '
      f'Q_cool = {y_ref[8*n+2]:.6f}, C(theta-1) = {C_HEAT*(y_ref[8*n]-1):.6f}')
for tol in (0.0, 1e-4, 1e-3):
    prev = None
    for dt in (2.0, 1.0, 0.5, 0.25, 0.125):
        m = new_model(tol)
        out = m.run(T_END, dt, diag_every=10**9)
        y = pack(m)
        errE = np.linalg.norm(y[:4*n] - y_ref[:4*n])/np.linalg.norm(y_ref[:4*n])
        order = '' if prev is None else f' order = {np.log2(prev/errE):.2f}'
        print(f'tol = {tol:g} dt = {dt:5.3f}: rel err E = {errE:.3e}, theta = {m.theta:.6f} '
              f'(err {m.theta - y_ref[8*n]:+.2e}), Q_cool err = {m.Q_cool - y_ref[8*n+2]:+.2e}, '
              f'Q_loss err = {m.Q_loss - y_ref[8*n+1]:+.2e}, '
              f'budget_err/Q_loss = {out["budget_err"][-1]/m.Q_loss:+.2e}{order}')
        prev = errE

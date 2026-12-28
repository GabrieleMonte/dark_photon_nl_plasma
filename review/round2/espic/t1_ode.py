"""Independent port of the k = 0 (uniform-mode) update, drive and P_in/Q_in bookkeeping of
espic.ESPIC2D.step for a cold, uniform plasma (no grid field): is the swept deposit Q_lin?

u_e, u_i: mean velocities at half steps; E0 at integer steps; drive E_DP cos(phi(t^n)).
"""
import numpy as np
import numba as nb

MU = 1/1836.15267


@nb.njit(cache=True)
def sweep(E_DP, wdot, t_cross, T_end, dt, omega_c, ue0, ui0, n_keep):
    n = int(round(T_end/dt))
    E0, ue, ui, Q = 0.0, ue0, ui0, 0.0
    t = 0.0
    every = max(1, n//n_keep)
    ts = np.empty(n//every + 1)
    Qs = np.empty(n//every + 1)
    Ws = np.empty(n//every + 1)
    j = 0
    for i in range(n):
        phi = omega_c*t + 0.5*wdot*((t - t_cross)**2 - t_cross**2)
        E_ext = E_DP*np.cos(phi)
        ue_new = ue - dt*(E0 + E_ext)              # q/m = -1
        ui_new = ui + MU*dt*(E0 + E_ext)           # q/m = +mu
        P_in = 2*(-1.0)*0.5*(ue + ue_new)*E_ext + 2*(+1.0)*0.5*(ui + ui_new)*E_ext
        Q_c = Q + 0.5*dt*P_in
        if i % every == 0:
            ts[j] = t
            Qs[j] = Q_c
            Ws[j] = E0*E0 + ue*ue_new
            j += 1
        Q += dt*P_in
        E0 = E0 - dt*(-ue_new + ui_new)
        ue, ui = ue_new, ui_new
        t += dt
    return ts[:j], Qs[:j], Ws[:j]


if __name__ == '__main__':
    dt = 0.1
    Om_res = (2/dt)*np.arcsin(0.5*dt*np.sqrt(1 + MU))
    for name, E, wd, tc, T in (('P1', 1e-4, 1e-8, 2e5, 4e5), ('H3', 3e-4, 1e-8, 189600.0, 568800.0),
                               ('HHS1D', 0.1, 2e-5, 1e4, 2e4)):
        Qlin = np.pi*E**2/(2*wd)
        for lab, om in (('Omega_res', Om_res), ('sqrt(1+mu)', np.sqrt(1 + MU))):
            t, Q, W = sweep(E, wd, tc, T, dt, om, 0.0, 0.0, 400000)
            tail = t > t[-1] - 0.1*(T - tc)
            print(f'{name:6s} drive centred on {lab:11s}: Q_in(end)/Q_lin = {Q[-1]/Qlin:.4f}, '
                  f'mean over last 10% of the post-crossing time = {Q[tail].mean()/Qlin:.4f}, '
                  f'W0(end)/Q_lin = {W[-1]/Qlin:.4f}, Q at crossing = {Q[np.searchsorted(t, tc)]/Qlin:.4f}')

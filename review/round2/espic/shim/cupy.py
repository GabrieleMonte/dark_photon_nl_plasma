"""CPU stand-in for cupy, enough to run the repository's espic.py unmodified on a login node.

Everything forwards to numpy except RawKernel, which returns a numba port (line by line) of the
CUDA kernel 'push_deposit' of espic.py, and zeros, whose result has the .get() of a cupy array.
"""
import math

import numpy as np
import numba as nb

fft = np.fft
random = np.random
float64, int64 = np.float64, np.int64


class Arr(np.ndarray):
    def get(self):
        return np.asarray(self)


def zeros(shape, dtype=np.float64):
    return np.zeros(shape, dtype=dtype).view(Arr)


def asnumpy(a):
    return np.asarray(a)


@nb.njit(cache=True)
def _push_deposit(x, y, vx, vy, Ex, Ey, dens, acc, n, N, Ny, inv_dx, L, Ly, qm_dt, ex0, ey0, dt):
    s_vx = 0.0
    s_vy = 0.0
    s_v2 = 0.0
    s_vv = 0.0
    for i in range(n):
        # gather E at x^n (cloud-in-cell)
        gx = x[i]*inv_dx
        gy = y[i]*inv_dx
        ix = int(math.floor(gx))
        iy = int(math.floor(gy))
        fx = gx - ix
        fy = gy - iy
        ix = ((ix % N) + N) % N
        iy = ((iy % Ny) + Ny) % Ny
        jx = (ix + 1) % N
        jy = (iy + 1) % Ny
        w00 = (1 - fx)*(1 - fy)
        w10 = fx*(1 - fy)
        w01 = (1 - fx)*fy
        w11 = fx*fy
        a = ix*Ny + iy
        b = jx*Ny + iy
        c = ix*Ny + jy
        d = jx*Ny + jy
        exp_ = w00*Ex[a] + w10*Ex[b] + w01*Ex[c] + w11*Ex[d]
        eyp_ = w00*Ey[a] + w10*Ey[b] + w01*Ey[c] + w11*Ey[d]

        # kick and drift
        ux = vx[i]
        uy = vy[i]
        nx = ux + qm_dt*(exp_ + ex0)
        ny = uy + qm_dt*(eyp_ + ey0)
        vx[i] = nx
        vy[i] = ny
        xn = x[i] + dt*nx
        yn = y[i] + dt*ny
        xn -= L*math.floor(xn/L)
        yn -= Ly*math.floor(yn/Ly)
        x[i] = xn
        y[i] = yn

        # deposit at x^{n+1}
        gx = xn*inv_dx
        gy = yn*inv_dx
        ix = int(math.floor(gx))
        iy = int(math.floor(gy))
        fx = gx - ix
        fy = gy - iy
        ix = ((ix % N) + N) % N
        iy = ((iy % Ny) + Ny) % Ny
        jx = (ix + 1) % N
        jy = (iy + 1) % Ny
        dens[ix*Ny + iy] += (1 - fx)*(1 - fy)
        dens[jx*Ny + iy] += fx*(1 - fy)
        dens[ix*Ny + jy] += (1 - fx)*fy
        dens[jx*Ny + jy] += fx*fy

        s_vx += nx
        s_vy += ny
        s_v2 += nx*nx + ny*ny
        s_vv += ux*nx + uy*ny
    acc[0] += s_vx
    acc[1] += s_vy
    acc[2] += s_v2
    acc[3] += s_vv


class RawKernel:
    def __init__(self, src, name):
        if name != 'push_deposit':
            raise ValueError(name)

    def __call__(self, grid, block, args):
        (x, y, vx, vy, Ex, Ey, dens, acc, n, N, Ny, inv_dx, L, Ly, qm_dt, ex0, ey0, dt) = args
        _push_deposit(x, y, vx, vy, np.ascontiguousarray(Ex).reshape(-1),
                      np.ascontiguousarray(Ey).reshape(-1), dens.reshape(-1), acc, int(n), int(N),
                      int(Ny), float(inv_dx), float(L), float(Ly), float(qm_dt), float(ex0),
                      float(ey0), float(dt))


def __getattr__(name):
    return getattr(np, name)

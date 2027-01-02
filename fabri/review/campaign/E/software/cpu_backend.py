"""Serial NumPy/numba stand-in copied from Gab's E0 test, for wrapper checks only."""
import math,types
import numpy as np

def fake_cupy():
    """Module 'cupy' forwarding to numpy, with a numba port of push_deposit."""
    try:
        import numba as nb
        jit = nb.njit(cache=False)
    except ImportError:
        # The production container need not carry numba. This is the identical
        # serial port on a deliberately tiny CPU-only qualification grid.
        jit = lambda function: function

    cp = types.ModuleType('cupy')

    class Arr(np.ndarray):
        def get(self):
            return np.asarray(self)

    @jit
    def push(x, y, vx, vy, Ex, Ey, dens, acc, n, N, Ny, inv_dx, L, Ly, qm_dt, ex0, ey0, dt):
        s_vx, s_vy, s_v2, s_vv, s_ev = 0.0, 0.0, 0.0, 0.0, 0.0
        for i in range(n):
            gx, gy = x[i]*inv_dx, y[i]*inv_dx
            ix, iy = int(math.floor(gx)), int(math.floor(gy))
            fx, fy = gx - ix, gy - iy
            ix, iy = ((ix % N) + N) % N, ((iy % Ny) + Ny) % Ny
            jx, jy = (ix + 1) % N, (iy + 1) % Ny
            w00, w10, w01, w11 = (1 - fx)*(1 - fy), fx*(1 - fy), (1 - fx)*fy, fx*fy
            a, b, c, d = ix*Ny + iy, jx*Ny + iy, ix*Ny + jy, jx*Ny + jy
            exp_ = w00*Ex[a] + w10*Ex[b] + w01*Ex[c] + w11*Ex[d]
            eyp_ = w00*Ey[a] + w10*Ey[b] + w01*Ey[c] + w11*Ey[d]

            ux, uy = vx[i], vy[i]
            nx, ny = ux + qm_dt*(exp_ + ex0), uy + qm_dt*(eyp_ + ey0)
            vx[i], vy[i] = nx, ny
            xn, yn = x[i] + dt*nx, y[i] + dt*ny
            xn -= L*math.floor(xn/L)
            yn -= Ly*math.floor(yn/Ly)
            x[i], y[i] = xn, yn

            gx, gy = xn*inv_dx, yn*inv_dx
            ix, iy = int(math.floor(gx)), int(math.floor(gy))
            fx, fy = gx - ix, gy - iy
            ix, iy = ((ix % N) + N) % N, ((iy % Ny) + Ny) % Ny
            jx, jy = (ix + 1) % N, (iy + 1) % Ny
            dens[ix*Ny + iy] += (1 - fx)*(1 - fy)
            dens[jx*Ny + iy] += fx*(1 - fy)
            dens[ix*Ny + jy] += (1 - fx)*fy
            dens[jx*Ny + jy] += fx*fy

            s_vx += nx
            s_vy += ny
            s_v2 += nx*nx + ny*ny
            s_vv += ux*nx + uy*ny
            s_ev += exp_*(ux + nx) + eyp_*(uy + ny)
        acc[0] += s_vx
        acc[1] += s_vy
        acc[2] += s_v2
        acc[3] += s_vv
        if acc.shape[0] > 4:                  # HEAD's kernel has four accumulators
            acc[4] += s_ev

    class RawKernel:
        def __init__(self, src, name):
            if name != 'push_deposit':
                raise ValueError(f'no CPU port of kernel {name!r}')

        def __call__(self, grid, block, args):
            (x, y, vx, vy, Ex, Ey, dens, acc, n, N, Ny, inv_dx, L, Ly, qm_dt, ex0, ey0,
             dt) = args
            push(x, y, vx, vy, np.ascontiguousarray(Ex).reshape(-1),
                 np.ascontiguousarray(Ey).reshape(-1), dens.reshape(-1), acc, int(n), int(N),
                 int(Ny), float(inv_dx), float(L), float(Ly), float(qm_dt), float(ex0),
                 float(ey0), float(dt))

    for name in ('fft', 'random', 'float64', 'int64', 'floor', 'sqrt', 'sin', 'abs', 'argsort',
                 'bincount', 'asarray', 'ascontiguousarray'):
        setattr(cp, name, getattr(np, name))
    cp.zeros = lambda shape, dtype=np.float64: np.zeros(shape, dtype=dtype).view(Arr)
    cp.asnumpy = np.asarray
    cp.RawKernel = RawKernel
    return cp

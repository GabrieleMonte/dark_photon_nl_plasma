"""
2D electrostatic particle-in-cell code for a plasma driven by a uniform dark-photon field.

Kinetic counterpart of zakharov.py, in the same units, so a swept
resonance can be compared run for run. Electrons and ions, 2D2V, periodic box, GPU (cupy).
The box is N x Ny cells of the same size dx (square by default).

Quasi-1D runs (thin box, Ny << N): a field mode with ky != 0 exists only for
|ky| = 2 pi j/(Ny dx) below the grid Nyquist wavenumber pi/dx, which is always removed. Ny = 1
and Ny = 2 therefore keep ky = 0 alone, for any Poisson filter. Ny = 4 adds |ky| = pi/(2 dx),
which the default filter multiplies by exp(-1.5^8)/S^2 ~ 1e-11; Ny = 8 adds |ky| = pi/(4 dx),
where the default filter is ~1, so that box is not 1D. With ky = 0 alone E_y = 0 and E_x does
not depend on y; the cloud-in-cell weights in y sum to one, so rho(ky = 0) does not depend on
the y positions either. The only force along y is then the uniform field E_0y, an oscillation
seeded by the noise of the mean velocity (amplitude ~ n_part^-1/2 v_th), which does not act
on x. The x-dynamics is that of a 1D1V code with Ny*ppc particles per x-cell, and K_e, K_i
carry the inert energy m <v_y^2> = 1 W_* (electrons), Ti/Te W_* (ions).

Units (normalized):
    x in lambda_De,  t in 1/omega_pe,  v in v_th,e = sqrt(T_e/m_e),
    E in sqrt(4 pi n0 T_e), i.e. E_hat = e E/(m_e omega_pe v_th,e),
    energy densities in W_* = n0 T_e/2:
        field     <E^2>,     electron kinetic <v_e^2>,     ion kinetic (m_i/m_e) <v_i^2>.

Equations, species s with charge q_s = +-1 and mass m_s [m_e]:
    dv/dt = (q_s/m_s) (E_grid(x) + E_0 + E_DP cos(phi(t)) e_x),   dx/dt = v
    div E_grid = sum_s q_s n_s/n0          (k != 0, spectral, shape-compensated, see below)
    dE_0/dt = -sum_s q_s <v_s>             (k = 0: Ampere's law for the uniform mode)
    phi(t) = Omega_res t + Delta0 t + (wdot/2) ((t - t_cross)^2 - t_cross^2)
The uniform mode cannot be obtained from Poisson's equation in a periodic box, so it is
advanced from the mean current; it is the mode the dark photon drives resonantly.

Time stepping: leapfrog. x, E_0 and the fields at integer steps, v at half steps. The uniform
mode then oscillates at Omega_res = (2/dt) asin(dt sqrt(1 + m_e/m_i)/2), not at 1; the drive
phase uses this value so that Delta = 0 is exactly on resonance.

Energy bookkeeping [W_*, W_* omega_pe]:
    K_s = (m_s/2) <v^{n-1/2} . v^{n+1/2}> x 2      (time-centred kinetic energy)
    P_in = 2 E_DP cos(phi) sum_s q_s <v_x,s>         (work done by the drive)
    budget_err = (U + K_e + K_i) - (U + K_e + K_i)(0) - Q_in + Q_cool
with U = U_grid + U0, U_grid = <E_grid^2>, U0 = |E_0|^2. Without a collision operator, any
secular budget error is numerical heating.

Discrete energy identity (E0 of next_runs/RUN_PLAN.md). The kick v^+ = v^- + (q/m) dt E_p,
E_p = E_grid(x^n) + E_0^n + E_DP cos(phi^n) e_x, gives per particle, exactly,
    m (|v^+|^2 - |v^-|^2) = 2 q dt E_p . vbar,     vbar = (v^- + v^+)/2,
so the kinetic energy changes by the work of the three fields with the same time-centred
velocities: the drive (P_in above, so Q_in is already this exact work), the uniform mode
(which U0 returns to up to a bounded time-centring term: summation by parts of the Ampere
update) and the grid field, P_grid = 2 sum_s q_s <E_grid(x^n) . vbar>. The energy the grid
field exchanges with the particles is the interaction energy with the same filtered Green's
function, U_int = <rho phi>, phi_k = filt(k) rho_k/k^2, not U_grid = sum filt^2 |rho_k|^2/k^2.
U_int would be conserved, dU_int/dt = -P_grid, if the CIC gather of the spectral gradient were
the gradient of the CIC-interpolated potential; it is not (this momentum-conserving scheme is
not energy-conserving: grid-scale noise and aliasing), and leapfrog adds its own error. The
difference Q_num = Q_grid + U_int - U_int(0) is the numerical heating, ~1.2e-7 W_* omega_pe at
dx = 1, ppc = 256 (P1's 4.9% residual: 1.17e-7 x 4e5). Extra diagnostics:
    U_int       interaction energy <rho phi> of the grid field at t^n
    Q_grid      work of the grid field on the particles up to t^n (centred like Q_in)
    Q_num       Q_grid + U_int - U_int(0): energy the scheme creates (numerical heating)
    budget_res  (U0 + K_e + K_i) - (...)(0) - Q_in - Q_grid + Q_cool = budget_err - Q_num
                - [U_grid - U_int](0..n): the work accounting itself, zero up to time-centring
                (kinetic energy as m v^- . v^+, the uniform-mode exchange) and round-off.
Q_cool in budget_res counts the thermostat applications before step n (an application at the
end of step n acts on v^{n+1/2}, which the K_s of row n has not seen yet).

Electron thermostat (optional, cool_every > 0): every cool_every steps the electron velocities
are rescaled about their mean, v -> u + s (v - u), to hold the electron thermal energy at its
initial value; only excess energy is removed (s <= 1). This is Compton drag on non-relativistic
electrons (dv/dt = -nu v) without its diffusion: the shape of f_e, tails included, is kept, and
the uniform sloshing u is untouched. Ions are not cooled. The energy removed is Q_cool.

Shape: cloud-in-cell for both deposit and gather, so the force on a particle carries the
factor S(k)^2 = sinc^4(kx dx/2) sinc^4(ky dx/2). Uncompensated (or with extra binomial smoothing)
this lowers the Langmuir dispersion term 1.5 k^2 by ~14% dx^2 [lambda_De^2] -- several |zeta|
of sideband detuning. The Green's function therefore divides by S(k)^2 and applies a
super-Gaussian cutoff exp(-(k/k_f)^8), k_f = pi/(3 dx), per direction, to keep the
compensation from amplifying grid-scale noise. It is real and even, so momentum is conserved.
At dx = 1, ppc = 256 this heats 1.2e-7 W_* omega_pe against 4.6e-7 for a binomial filter and
8e-7 for k_f = pi/(2 dx) (scan 2026-12-05); k_f ~ 1/lambda_De keeps the Landau-damped range.

Poisson filters (keyword poisson_filter; the factor multiplying 1/k^2 in the Green's function),
with C(k_f) = exp(-(kx/k_f)^8 - (ky/k_f)^8):
    'comp_pi3'   C(pi/(3 dx))/S(k)^2     (default, described above)
    'comp_pi2'   C(pi/(2 dx))/S(k)^2
    'comp_2pi3'  C(2 pi/(3 dx))/S(k)^2
    'cut_pi3'    C(pi/(3 dx))            (cutoff without shape compensation)
    'binom'      cos^2(kx dx/2) cos^2(ky dx/2)   (one binomial pass per direction)
    'raw'        1                       (plain CIC operator)
validate_espic.py (stage 'filters') measures heating, uniform-mode frequency and Landau damping
for each of them.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np

try:
    import cupy as cp
except ImportError:           # the code needs a GPU; import errors surface on construction
    cp = None


me_over_mp = 1/1836.15267
DIAG_KEYS = ('t', 'W0', 'U_grid', 'K_e', 'K_i', 'P_in', 'Q_in', 'Q_cool', 'budget_err',
             'nu_rms', 'U_int', 'Q_grid', 'Q_num', 'budget_res')
ENERGY_KEYS = DIAG_KEYS[-4:]  # added 2026-12-29 (RUN_PLAN E0); older tables lack them
POISSON_FILTERS = ('binom', 'raw', 'comp_pi3', 'comp_pi2', 'comp_2pi3', 'cut_pi3')
_DEPOSIT_CHUNK = 2**26        # particles per pass of the load-time deposit (0.5 GB arrays)

_PUSH_SRC = r'''
extern "C" __global__
void push_deposit(double* x, double* y, double* vx, double* vy,
                  const double* Ex, const double* Ey, double* dens, double* acc,
                  const long n, const int N, const int Ny, const double inv_dx,
                  const double L, const double Ly, const double qm_dt, const double ex0,
                  const double ey0, const double dt)
{
    // grid: N x Ny cells, flat index ix * Ny + iy; box L x Ly
    // acc: [sum vx_new, sum vy_new, sum v_new^2, sum v_old . v_new,
    //       sum E_grid . (v_old + v_new)]   (the last: twice the grid-field work per dt q)
    double s_vx = 0.0, s_vy = 0.0, s_v2 = 0.0, s_vv = 0.0, s_ev = 0.0;
    for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < n;
         i += (long)blockDim.x * gridDim.x) {
        // --- gather E at x^n (cloud-in-cell) ---
        double gx = x[i] * inv_dx, gy = y[i] * inv_dx;
        int ix = (int)floor(gx), iy = (int)floor(gy);
        double fx = gx - ix, fy = gy - iy;
        ix = ((ix % N) + N) % N;  iy = ((iy % Ny) + Ny) % Ny;
        int jx = (ix + 1) % N, jy = (iy + 1) % Ny;
        double w00 = (1 - fx) * (1 - fy), w10 = fx * (1 - fy);
        double w01 = (1 - fx) * fy,       w11 = fx * fy;
        long a = (long)ix * Ny + iy, b = (long)jx * Ny + iy;
        long c = (long)ix * Ny + jy, d = (long)jx * Ny + jy;
        double exp_ = w00 * Ex[a] + w10 * Ex[b] + w01 * Ex[c] + w11 * Ex[d];
        double eyp_ = w00 * Ey[a] + w10 * Ey[b] + w01 * Ey[c] + w11 * Ey[d];

        // --- kick and drift ---
        double ux = vx[i], uy = vy[i];
        double nx = ux + qm_dt * (exp_ + ex0), ny = uy + qm_dt * (eyp_ + ey0);
        vx[i] = nx;  vy[i] = ny;
        double xn = x[i] + dt * nx, yn = y[i] + dt * ny;
        xn -= L * floor(xn / L);  yn -= Ly * floor(yn / Ly);
        x[i] = xn;  y[i] = yn;

        // --- deposit at x^{n+1} (particle counts; normalized by the caller) ---
        gx = xn * inv_dx;  gy = yn * inv_dx;
        ix = (int)floor(gx);  iy = (int)floor(gy);
        fx = gx - ix;  fy = gy - iy;
        ix = ((ix % N) + N) % N;  iy = ((iy % Ny) + Ny) % Ny;
        jx = (ix + 1) % N;  jy = (iy + 1) % Ny;
        atomicAdd(&dens[(long)ix * Ny + iy], (1 - fx) * (1 - fy));
        atomicAdd(&dens[(long)jx * Ny + iy], fx * (1 - fy));
        atomicAdd(&dens[(long)ix * Ny + jy], (1 - fx) * fy);
        atomicAdd(&dens[(long)jx * Ny + jy], fx * fy);

        s_vx += nx;  s_vy += ny;  s_v2 += nx * nx + ny * ny;  s_vv += ux * nx + uy * ny;
        s_ev += exp_ * (ux + nx) + eyp_ * (uy + ny);
    }
    // --- block reduction of the velocity sums ---
    for (int off = 16; off > 0; off >>= 1) {
        s_vx += __shfl_down_sync(0xffffffff, s_vx, off);
        s_vy += __shfl_down_sync(0xffffffff, s_vy, off);
        s_v2 += __shfl_down_sync(0xffffffff, s_v2, off);
        s_vv += __shfl_down_sync(0xffffffff, s_vv, off);
        s_ev += __shfl_down_sync(0xffffffff, s_ev, off);
    }
    if ((threadIdx.x & 31) == 0) {
        atomicAdd(&acc[0], s_vx);  atomicAdd(&acc[1], s_vy);
        atomicAdd(&acc[2], s_v2);  atomicAdd(&acc[3], s_vv);
        atomicAdd(&acc[4], s_ev);
    }
}
'''


def savez_atomic(path, **arrays):
    """np.savez to a temporary file, then rename over `path` (no torn checkpoints)."""
    path = Path(path)
    tmp = path.with_name(path.name + '.tmp.npz')
    np.savez(tmp, **arrays)
    os.replace(tmp, path)


def poisson_filter_of_k(name, kx, ky, dx):
    """Filter multiplying 1/k^2 in the Poisson Green's function (see the module docstring).

    Parameters
    ----------
    name : str
        One of POISSON_FILTERS.
    kx, ky : ndarray
        Wavevector components on the FFT grid [1/lambda_De].
    dx : float
        Cell size [lambda_De].

    Returns
    -------
    filt : ndarray
        Real, even in kx and ky, same shape as kx.

    Raises
    ------
    ValueError
        If name is not one of POISSON_FILTERS.
    """
    if name not in POISSON_FILTERS:
        raise ValueError(f'unknown poisson_filter {name!r}; choose one of {POISSON_FILTERS}')
    if name == 'binom':
        return np.cos(0.5*kx*dx)**2*np.cos(0.5*ky*dx)**2
    if name == 'raw':
        return np.ones_like(kx)

    # Cutoff wavenumber k_f [1/lambda_De]:
    kind, cutoff = name.split('_')
    k_f = {'pi3': np.pi/(3*dx), 'pi2': np.pi/(2*dx), '2pi3': 2*np.pi/(3*dx)}[cutoff]
    if kind == 'cut':
        return np.exp(-(kx/k_f)**8 - (ky/k_f)**8)
    shape2 = (np.sinc(0.5*kx*dx/np.pi)*np.sinc(0.5*ky*dx/np.pi))**4
    return np.exp(-(kx/k_f)**8 - (ky/k_f)**8)/shape2


class ESPIC2D:
    """Driven 2D2V electrostatic PIC with electrons and one ion species.

    Parameters
    ----------
    N : int
        Grid cells per side (along x when Ny is given).
    L : float
        Box side along x [lambda_De]; the cell size is dx = L/N in both directions.
    ppc : int
        Macroparticles per cell per species.
    E_DP : float
        Drive amplitude v_q^D/v_th,e (along x).
    mu : float
        m_e/m_i.
    Ti_over_Te : float
        Ion to electron temperature ratio.
    Delta0, wdot, t_cross : float
        Detuning at t_cross [omega_pe], sweep rate [omega_pe^2], crossing time [1/omega_pe].
        wdot = 0 and Delta0 = 0 hold the drive on resonance.
    dt : float
        Time step [1/omega_pe].
    smooth : bool
        True (default) applies poisson_filter; False gives the raw CIC operator whatever
        poisson_filter is (same as poisson_filter='raw').
    poisson_filter : str
        Filter of the Poisson Green's function, one of POISSON_FILTERS; the default
        'comp_pi3' is shape compensation with the cutoff k_f = pi/(3 dx).
    seed : int
        Random seed for positions and velocities.
    sort_every : int
        Reorder particles by cell every this many steps (0 = never); improves memory locality
        of the gather and the atomic deposit, does not change the physics.
    cool_every : int
        Steps between electron thermostat applications (0 = off); see the module docstring.
    Ny : int or None
        Grid cells along y (box side Ly = Ny dx); None gives the square box, Ny = N. A thin
        box is a quasi-1D run, see the module docstring.
    """

    def __init__(self, N: int, L: float, ppc: int, E_DP: float, mu: float = me_over_mp,
                 Ti_over_Te: float = 1.0, Delta0: float = 0.0, wdot: float = 0.0,
                 t_cross: float = 0.0, dt: float = 0.1, smooth: bool = True, seed: int = 0,
                 sort_every: int = 0, cool_every: int = 0, poisson_filter: str = 'comp_pi3',
                 Ny: int | None = None):
        if cp is None:
            raise RuntimeError('ESPIC2D needs cupy and a GPU')
        if poisson_filter not in POISSON_FILTERS:
            raise ValueError(f'unknown poisson_filter {poisson_filter!r}; choose one of '
                             f'{POISSON_FILTERS}')
        for name, val in (('N', N), ('L', L), ('ppc', ppc), ('dt', dt), ('mu', mu),
                          ('Ti_over_Te', Ti_over_Te)):
            if not np.isfinite(val) or val <= 0:
                raise ValueError(f'{name} must be finite and positive, got {val}')
        if E_DP < 0 or wdot < 0:
            raise ValueError(f'E_DP and wdot must be non-negative, got {E_DP}, {wdot}')
        if dt > 0.5:
            raise ValueError(f'dt = {dt} is too coarse for the plasma oscillation (use <= 0.5)')
        if Ny is not None and (Ny != int(Ny) or Ny < 1):
            raise ValueError(f'Ny must be a positive integer or None, got {Ny}')

        self.N, self.L, self.ppc = int(N), float(L), int(ppc)
        self.dx = self.L/self.N                                        # [lambda_De]
        self.Ny = self.N if Ny is None else int(Ny)
        self.Ly = self.L if self.Ny == self.N else self.Ny*self.dx     # [lambda_De]
        self.E_DP, self.mu, self.Ti_over_Te = float(E_DP), float(mu), float(Ti_over_Te)
        self.Delta0, self.wdot, self.t_cross = float(Delta0), float(wdot), float(t_cross)
        self.dt, self.smooth, self.seed = float(dt), bool(smooth), int(seed)
        self.sort_every, self.cool_every = int(sort_every), int(cool_every)
        self.poisson_filter = poisson_filter if self.smooth else 'raw'
        self.m_i = 1/self.mu                                           # [m_e]
        self.Omega_res = (2/self.dt)*np.arcsin(0.5*self.dt*np.sqrt(1 + self.mu))   # [omega_pe]

        # --- Spectral Poisson operator (k != 0), with the smoothing filter ---
        k1 = 2*np.pi*np.fft.fftfreq(self.N, d=self.dx)                 # [1/lambda_De]
        k1y = 2*np.pi*np.fft.fftfreq(self.Ny, d=self.dx)
        kx, ky = np.meshgrid(k1, k1y, indexing='ij')
        k2 = kx**2 + ky**2
        filt = poisson_filter_of_k(self.poisson_filter, kx, ky, self.dx)
        nyq = (np.abs(kx) >= np.pi/self.dx - 1e-12) | (np.abs(ky) >= np.pi/self.dx - 1e-12)
        green = np.where((k2 > 0) & ~nyq, filt/np.where(k2 > 0, k2, 1.0), 0.0)
        self._gx = cp.asarray(-1j*kx*green)                            # E_k = -i k rho_k/k^2
        self._gy = cp.asarray(-1j*ky*green)
        self._green = cp.asarray(green)                                # phi_k = green rho_k

        self._kernel = cp.RawKernel(_PUSH_SRC, 'push_deposit')
        self._acc = cp.zeros(5, dtype=cp.float64)
        self.n_part = self.ppc*self.N*self.Ny
        self._load()

    # --- Initial state ---

    def _load(self):
        """Uniform random positions (ions on top of electrons) and Maxwellian velocities."""
        rng = cp.random.default_rng(self.seed)
        n = self.n_part
        x = rng.random(n, dtype=cp.float64)*self.L
        y = rng.random(n, dtype=cp.float64)*self.Ly
        sig_i = np.sqrt(self.Ti_over_Te*self.mu)                       # [v_th,e]
        self.sp = {
            'e': {'q': -1.0, 'm': 1.0, 'x': x, 'y': y.copy(),
                  'vx': rng.standard_normal(n, dtype=cp.float64),
                  'vy': rng.standard_normal(n, dtype=cp.float64)},
            'i': {'q': 1.0, 'm': self.m_i, 'x': x.copy(), 'y': y,
                  'vx': sig_i*rng.standard_normal(n, dtype=cp.float64),
                  'vy': sig_i*rng.standard_normal(n, dtype=cp.float64)},
        }
        for s in self.sp.values():
            s['dens'] = self._deposit(s['x'], s['y'])
        self.E0 = np.zeros(2)                                          # uniform field
        self.u_mean = {name: np.array([float(s['vx'].mean()), float(s['vy'].mean())])
                       for name, s in self.sp.items()}
        self.t, self.step_count = 0.0, 0
        self.Q_in, self.Q_cool = 0.0, 0.0
        self.E_tot0, self.Q_ref, self.Q_cool_ref = None, 0.0, 0.0
        self.Q_grid, self.Q_grid_ref, self.U_int0, self.E_part0 = 0.0, 0.0, None, None
        self.Q_cool_res_ref = 0.0
        self.K_th_target = self.thermal_energy_e()                     # [W_*]

    def _deposit(self, x, y):
        """Cloud-in-cell particle counts per cell divided by ppc (density in n0) -- host path
        used only at load; the time loop deposits inside the push kernel."""
        n_cells = self.N*self.Ny
        dens = cp.zeros(n_cells, dtype=cp.float64)
        # In passes of _DEPOSIT_CHUNK particles, to bound the temporaries of large runs:
        for start in range(0, x.size, _DEPOSIT_CHUNK):
            xc, yc = x[start:start + _DEPOSIT_CHUNK], y[start:start + _DEPOSIT_CHUNK]
            gx, gy = xc/self.dx, yc/self.dx
            ix, iy = cp.floor(gx).astype(cp.int64), cp.floor(gy).astype(cp.int64)
            fx, fy = gx - ix, gy - iy
            ix, iy = ix % self.N, iy % self.Ny
            jx, jy = (ix + 1) % self.N, (iy + 1) % self.Ny
            for a, b, w in ((ix, iy, (1 - fx)*(1 - fy)), (jx, iy, fx*(1 - fy)),
                            (ix, jy, (1 - fx)*fy), (jx, jy, fx*fy)):
                dens += cp.bincount(a*self.Ny + b, weights=w, minlength=n_cells)
        return dens.reshape(self.N, self.Ny)/self.ppc

    def sort_particles(self):
        """Reorder each species by cell index (row-major, x slow)."""
        for s in self.sp.values():
            ix = cp.floor(s['x']/self.dx).astype(cp.int64) % self.N
            iy = cp.floor(s['y']/self.dx).astype(cp.int64) % self.Ny
            order = cp.argsort(ix*self.Ny + iy)
            for key in ('x', 'y', 'vx', 'vy'):
                s[key] = s[key][order]

    def thermal_energy_e(self) -> float:
        """Electron thermal energy m <|v - u|^2> about the mean velocity [W_*]."""
        s = self.sp['e']
        ux, uy = s['vx'].mean(), s['vy'].mean()
        return float(((s['vx'] - ux)**2 + (s['vy'] - uy)**2).mean())

    def cool_electrons(self):
        """Rescale electron velocities about their mean to the target thermal energy (never
        heats); add the energy removed to Q_cool."""
        s = self.sp['e']
        ux, uy = s['vx'].mean(), s['vy'].mean()
        K_th = float(((s['vx'] - ux)**2 + (s['vy'] - uy)**2).mean())
        if not np.isfinite(K_th) or K_th <= 0:
            raise FloatingPointError(f'electron thermal energy {K_th} at t = {self.t}')
        if K_th <= self.K_th_target:
            return
        scale = np.sqrt(self.K_th_target/K_th)
        s['vx'] = ux + scale*(s['vx'] - ux)
        s['vy'] = uy + scale*(s['vy'] - uy)
        self.Q_cool += K_th - self.K_th_target

    def perturb_electrons(self, alpha: float, mode: int):
        """Displace electrons along x to give delta n_e/n0 = -alpha cos(k x), k = 2 pi mode/L
        (for the Langmuir dispersion test)."""
        k = 2*np.pi*mode/self.L
        s = self.sp['e']
        s['x'] = (s['x'] + (alpha/k)*cp.sin(k*s['x'])) % self.L
        s['dens'] = self._deposit(s['x'], s['y'])

    def set_uniform_field(self, E0x: float):
        """Initial uniform field (for the free k = 0 oscillation test)."""
        self.E0 = np.array([float(E0x), 0.0])

    # --- Fields ---

    def phase(self, t: float) -> float:
        """Drive phase phi(t) [rad]."""
        tc = self.t_cross
        return (self.Omega_res + self.Delta0)*t + 0.5*self.wdot*((t - tc)**2 - tc**2)

    def drive(self, t: float) -> float:
        """Drive field E_DP cos(phi(t)) along x."""
        return self.E_DP*np.cos(self.phase(t))

    def grid_field(self):
        """E_grid (k != 0) from the charge density, and rho itself."""
        rho = self.sp['i']['dens'] - self.sp['e']['dens']
        rho_k = cp.fft.fft2(rho)
        Ex = cp.fft.ifft2(self._gx*rho_k).real
        Ey = cp.fft.ifft2(self._gy*rho_k).real
        return Ex, Ey, rho

    # --- Time stepping ---

    def step(self, diag: bool = False):
        """One leapfrog step from t^n to t^{n+1}. With diag, return the DIAG_KEYS values at t^n:
        grid and uniform field energy at t^n, time-centred kinetic energy m <v^- . v^+>, and
        the budget against the drive's work integrated to t^n; and the ENERGY_KEYS of the
        consistent work accounting (module docstring)."""
        dt, N = self.dt, self.N
        if self.sort_every and self.step_count % self.sort_every == 0:
            self.sort_particles()
        Ex, Ey, rho = self.grid_field()
        Ex, Ey = cp.ascontiguousarray(Ex), cp.ascontiguousarray(Ey)
        E_ext = self.drive(self.t)
        E0_n = self.E0.copy()
        if diag:
            U_grid = float((Ex**2 + Ey**2).mean())
            nu_rms = float(cp.sqrt(((self.sp['i']['dens'] - 1.0)**2).mean()))
            # <rho phi> by Parseval, phi_k = green rho_k (the field the particles feel) [W_*]
            U_int = float((self._green*cp.abs(cp.fft.fft2(rho))**2).sum())/(N*self.Ny)**2

        K, u_new, P_grid = {}, {}, 0.0
        threads, blocks = 256, 2048
        for name, s in self.sp.items():
            self._acc.fill(0)
            dens = cp.zeros((N, self.Ny), dtype=cp.float64)
            qm_dt = s['q']/s['m']*dt
            self._kernel((blocks,), (threads,),
                         (s['x'], s['y'], s['vx'], s['vy'], Ex, Ey, dens, self._acc,
                          np.int64(self.n_part), np.int32(N), np.int32(self.Ny),
                          np.float64(1/self.dx), np.float64(self.L), np.float64(self.Ly),
                          np.float64(qm_dt),
                          np.float64(E0_n[0] + E_ext), np.float64(E0_n[1]), np.float64(dt)))
            s['dens'] = dens/self.ppc
            acc = self._acc.get()/self.n_part
            u_new[name] = acc[:2]
            K[name] = s['m']*acc[3]                                    # m <v^- . v^+> [W_*]
            P_grid += s['q']*acc[4]                       # 2 q <E_grid . vbar> [W_* omega_pe]

        # --- Work by the drive at t^n, with time-centred velocities ---
        P_in = 0.0
        for name, s in self.sp.items():
            P_in += 2*s['q']*0.5*(self.u_mean[name][0] + u_new[name][0])*E_ext
        Q_c = self.Q_in + 0.5*dt*P_in                                  # work up to t^n
        self.Q_in += dt*P_in                                           # work up to t^{n+1/2}
        Q_grid_c = self.Q_grid + 0.5*dt*P_grid                         # grid work up to t^n
        self.Q_grid += dt*P_grid

        # --- Uniform mode: dE0/dt = -sum_s q_s <v_s> at t^{n+1/2} ---
        J0 = sum(s['q']*u_new[name] for name, s in self.sp.items())
        self.E0 = E0_n - dt*J0
        u_old_e = self.u_mean['e']
        self.u_mean = u_new
        t_n = self.t
        self.t += dt
        self.step_count += 1
        Q_cool_n = self.Q_cool                    # thermostat applications before this step
        if self.cool_every and self.step_count % self.cool_every == 0:
            self.cool_electrons()
        if not diag:
            return None

        U0 = float(E0_n @ E0_n)
        E_tot = U_grid + U0 + K['e'] + K['i']
        if self.E_tot0 is None:
            self.E_tot0, self.Q_ref, self.Q_cool_ref = E_tot, Q_c, self.Q_cool
        Q_cool = self.Q_cool - self.Q_cool_ref

        # --- Consistent work accounting (ENERGY_KEYS; see load_state for old checkpoints) ---
        E_part = U0 + K['e'] + K['i']
        if self.E_part0 is None:
            self.E_part0, self.U_int0, self.Q_grid_ref = E_part, U_int, Q_grid_c
            self.Q_cool_res_ref = Q_cool_n
        Q_grid = Q_grid_c - self.Q_grid_ref
        Q_num = Q_grid + U_int - self.U_int0
        budget_res = ((E_part - self.E_part0) - (Q_c - self.Q_ref) - Q_grid
                      + Q_cool_n - self.Q_cool_res_ref)
        return {'t': t_n, 'W0': U0 + float(u_old_e @ u_new['e']), 'U_grid': U_grid,
                'K_e': K['e'], 'K_i': K['i'], 'P_in': P_in, 'Q_in': Q_c - self.Q_ref,
                'Q_cool': Q_cool,
                'budget_err': (E_tot - self.E_tot0) - (Q_c - self.Q_ref) + Q_cool,
                'nu_rms': nu_rms, 'U_int': U_int, 'Q_grid': Q_grid, 'Q_num': Q_num,
                'budget_res': budget_res}

    def run(self, t_end: float, diag_every: int = 10, progress_every: int = 0) -> dict:
        """Advance to t_end; return the diagnostic series (DIAG_KEYS) as lists."""
        out = {key: [] for key in DIAG_KEYS}
        n_steps = int(round((t_end - self.t)/self.dt))
        for i in range(n_steps):
            d = self.step(diag=(self.step_count % diag_every == 0))
            if d is None:
                continue
            for key in DIAG_KEYS:
                out[key].append(d[key])
            if progress_every and self.step_count % progress_every < diag_every:
                print(f'  t = {d["t"]:10.1f}  W0 = {d["W0"]:.3e}  U = {d["U_grid"]:.3e}  '
                      f'Q_in = {d["Q_in"]:.3e}  err = {d["budget_err"]:.2e}', flush=True)
        return out

    # --- Checkpointing ---

    def save_state(self, path):
        """Write particles, uniform mode and accumulators to `path` (atomic)."""
        arrays = {'t': self.t, 'step_count': self.step_count, 'E0': self.E0,
                  'Q_in': self.Q_in, 'E_tot0': np.nan if self.E_tot0 is None else self.E_tot0,
                  'Q_ref': self.Q_ref, 'Q_cool': self.Q_cool, 'Q_cool_ref': self.Q_cool_ref,
                  'K_th_target': self.K_th_target, 'poisson_filter': self.poisson_filter,
                  'N': self.N, 'Ny': self.Ny,
                  'energy_acc': np.array([self.Q_grid, self.Q_grid_ref, self.Q_cool_res_ref,
                                          np.nan if self.U_int0 is None else self.U_int0,
                                          np.nan if self.E_part0 is None else self.E_part0])}
        for name, s in self.sp.items():
            for key in ('x', 'y', 'vx', 'vy'):
                arrays[f'{name}_{key}'] = cp.asnumpy(s[key])
            arrays[f'{name}_u'] = self.u_mean[name]
        savez_atomic(path, **arrays)

    def load_state(self, path):
        """Restore a state written by save_state. A checkpoint that records its grid and
        Poisson filter must match this solver's; older checkpoints carry no record and are
        accepted (one without the grid-work tally gives NaN Q_grid, Q_num and budget_res)."""
        z = np.load(path)
        if z['e_x'].size != self.n_part:
            raise ValueError(f'{path}: {z["e_x"].size} particles, expected {self.n_part}')
        if 'Ny' in z and (int(z['N']), int(z['Ny'])) != (self.N, self.Ny):
            raise ValueError(f'{path}: grid {int(z["N"])} x {int(z["Ny"])}, this solver has '
                             f'{self.N} x {self.Ny}')
        if 'poisson_filter' in z and str(z['poisson_filter']) != self.poisson_filter:
            raise ValueError(f'{path}: written with poisson_filter = {str(z["poisson_filter"])!r}, '
                             f'this solver uses {self.poisson_filter!r}')
        self.t, self.step_count = float(z['t']), int(z['step_count'])
        self.E0, self.Q_in = np.array(z['E0']), float(z['Q_in'])
        self.E_tot0 = None if np.isnan(z['E_tot0']) else float(z['E_tot0'])
        self.Q_ref = float(z['Q_ref'])
        if 'Q_cool' in z:                                              # older checkpoints
            self.Q_cool, self.Q_cool_ref = float(z['Q_cool']), float(z['Q_cool_ref'])
            self.K_th_target = float(z['K_th_target'])
        if 'energy_acc' in z:
            acc = [float(val) for val in z['energy_acc']]
            self.Q_grid, self.Q_grid_ref, self.Q_cool_res_ref = acc[:3]
            self.U_int0, self.E_part0 = (None if np.isnan(val) else val for val in acc[3:])
        else:     # written before the grid work was tallied: Q_grid, Q_num, budget_res NaN
            self.Q_grid = np.nan
            if self.E_tot0 is not None:
                self.E_part0 = self.U_int0 = np.nan
        for name, s in self.sp.items():
            for key in ('x', 'y', 'vx', 'vy'):
                s[key] = cp.asarray(z[f'{name}_{key}'])
            self.u_mean[name] = np.array(z[f'{name}_u'])
            s['dens'] = self._deposit(s['x'], s['y'])

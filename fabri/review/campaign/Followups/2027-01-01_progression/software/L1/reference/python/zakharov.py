"""
Driven Zakharov solver for dark-photon resonant conversion.

Independent check of Li, Lin, Xing & Zhang, arXiv:2611.40902, Eqs. (3a)-(3b). Periodic box in
1D, 2D or 3D; runs on GPU through cupy when available, otherwise numpy.

Units (dimensionless throughout):
    x in lambda_De = sqrt(T_e/m_e)/omega_p,  t in 1/omega_p,
    E in sqrt(n0 T_e), so |E|^2 = W/W_* with W_* = n0 T_e/2,  nu = delta n/n0.

In these units the paper's equations read

    i dE/dt = -(3/2) lap E + (1/2) P_L(nu E) + (1/2) E_DP exp(-i phi(t)) e_x - i Gamma(k) E
    nu'' + 2 Gamma_s(k) nu' - mu beta^2 lap nu = (mu/4) lap |E|^2

    mu = m_e/m_i,  beta^2 = 1 + 3 T_i/T_e,  E_DP = v_q^D/v_th (drive amplitude),
    Gamma(k) = Gamma_c (k^2 - k_c^2) Theta(k - k_c)  (Robinson & Newman: Gamma_c = 4, k_c = 0.25),
    Gamma_s(k) = nu_s omega_s(k),  omega_s = sqrt(mu beta^2) k  (no value given in the paper),
    phi(t) = int_0^t Delta dt',  Delta = omega_A' - omega_p = Delta0 + wdot (t - t_cross).

The uniform (k = 0) mode is a D-vector; finite-k modes are longitudinal. The quasistatic cavity
is nu = -|E|^2/(4 beta^2), i.e. the paper's delta n/n0 = -W/(4 beta^2 W_*).

Energy bookkeeping [W_*, omega_p W_*]:
    W0 = |E_0|^2,  Ws = sum_{k != 0} |E_k|^2,
    P_in = E_DP Im(conj(E_0x) exp(-i phi)),  P_loss = 2 sum_k Gamma(k) |E_k|^2.
The nonlinear term conserves plasmon number, so d(W0 + Ws)/dt = P_in - P_loss; run() tracks the
residual as 'budget_err'.

Drive envelope (optional, off by default): with T_on > 0 the drive amplitude is s(t) E_DP,
s(t) = sin^2(pi t/(2 T_on)) for t < T_on and 1 after, a gradual switch-on. The drive term of the
equation and P_in both carry s(t), so the budget above still closes. A subclass may override
envelope(t) with any other s(t) and set use_envelope = True. When the envelope is off, s is
never evaluated or multiplied, so runs without it are bit-identical to the code before it.

Time stepping: integrating-factor RK4 (Langmuir dispersion and damping exact), explicit for the
ion-acoustic part. Nonlinear products are dealiased with the 2/3 rule.
"""

from __future__ import annotations

import os
import time
from pathlib import Path

import numpy as np

try:
    import cupy as cp
    HAVE_CUPY = True
except ImportError:
    cp = None
    HAVE_CUPY = False


# ---------------------------------------------------------------------------
#  Defaults
# ---------------------------------------------------------------------------

me_over_mp = 1/1836.15267     # electron-to-proton mass ratio
Gamma_c_RN = 4.0              # short-scale damping coefficient [omega_p] (Robinson & Newman)
k_c_RN = 0.25                 # damping cutoff [1/lambda_De] (Robinson & Newman)
nu_s_def = 0.5                # ion-acoustic damping / frequency; unspecified in 2611.40902
_DEALIAS = 2/3                # 2/3-rule cutoff as a fraction of the grid Nyquist wavenumber

DIAG_KEYS = ('t', 'W0', 'Ws', 'P_in', 'P_loss', 'Q_in', 'Q_loss', 'budget_err', 'nu_rms')


# ---------------------------------------------------------------------------
#  I/O
# ---------------------------------------------------------------------------

def savez_atomic(path, **arrays):
    """np.savez to a temporary file, then rename over `path`.

    An interrupted write leaves the previous file intact instead of a truncated one (job
    62428898 died mid-write and left an unreadable _part.npz).
    """
    path = Path(path)
    tmp = path.with_name(path.name + '.tmp.npz')
    np.savez(tmp, **arrays)
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
#  Solver
# ---------------------------------------------------------------------------

class DrivenZakharov:
    """Periodic driven Zakharov system; holds the grid, the operators and the field state.

    Parameters
    ----------
    ndim : int
        Number of spatial dimensions (1, 2 or 3).
    N : int
        Grid points per dimension (even, >= 8).
    L : float
        Box side [lambda_De].
    E_DP : float
        Drive amplitude v_q^D/v_th.
    mu : float
        m_e/m_i.
    Ti_over_Te : float
        T_i/T_e, entering beta^2 = 1 + 3 T_i/T_e.
    Gamma_c, k_c : float
        Short-scale damping Gamma(k) = Gamma_c (k^2 - k_c^2) Theta(k - k_c)
        [omega_p, 1/lambda_De].
    nu_s : float
        Ion-acoustic damping rate as a fraction of omega_s(k).
    Delta0, wdot, t_cross : float
        Detuning Delta(t) = Delta0 + wdot (t - t_cross) [omega_p, omega_p^2, 1/omega_p].
    use_gpu : bool
        Use cupy when it is installed.
    T_on : float
        Drive switch-on time [1/omega_p]: envelope sin^2(pi t/(2 T_on)) for t < T_on (see the
        module docstring). 0 (default) = drive at full strength from t = 0, no envelope.
    """

    def __init__(self, ndim: int, N: int, L: float, E_DP: float, mu: float = me_over_mp,
                 Ti_over_Te: float = 1.0, Gamma_c: float = Gamma_c_RN, k_c: float = k_c_RN,
                 nu_s: float = nu_s_def, Delta0: float = 0.0, wdot: float = 0.0,
                 t_cross: float = 0.0, use_gpu: bool = True, T_on: float = 0.0):
        if ndim not in (1, 2, 3):
            raise ValueError(f'ndim must be 1, 2 or 3; got {ndim}')
        if N < 8 or N % 2:
            raise ValueError(f'N must be an even integer >= 8; got {N}')
        for name, val in (('L', L), ('mu', mu)):
            if not (np.isfinite(val) and val > 0):
                raise ValueError(f'{name} must be positive and finite; got {val}')
        for name, val in (('E_DP', E_DP), ('Ti_over_Te', Ti_over_Te), ('Gamma_c', Gamma_c),
                          ('k_c', k_c), ('nu_s', nu_s), ('T_on', T_on)):
            if not (np.isfinite(val) and val >= 0):
                raise ValueError(f'{name} must be non-negative and finite; got {val}')
        for name, val in (('Delta0', Delta0), ('wdot', wdot), ('t_cross', t_cross)):
            if not np.isfinite(val):
                raise ValueError(f'{name} must be finite; got {val}')

        self.xp = cp if (use_gpu and HAVE_CUPY) else np
        xp = self.xp

        self.ndim, self.N, self.L = ndim, N, L
        self.E_DP, self.mu, self.Ti_over_Te = E_DP, mu, Ti_over_Te
        self.beta2 = 1 + 3*Ti_over_Te
        self.Gamma_c, self.k_c, self.nu_s = Gamma_c, k_c, nu_s
        self.Delta0, self.wdot, self.t_cross = Delta0, wdot, t_cross
        self.T_on = T_on                    # drive switch-on time [1/omega_p]; 0 = none
        self.use_envelope = T_on > 0        # False: s(t) = 1 is never evaluated
        self.dx = L/N                       # [lambda_De]
        self.kmax = np.pi/self.dx           # Nyquist wavenumber [1/lambda_De]
        self.shape = (N,)*ndim
        self.origin = (0,)*ndim
        self.Ntot = N**ndim

        # --- Wavevectors and operators ---
        k1 = 2*np.pi*np.fft.fftfreq(N, d=self.dx)
        kvecs = np.meshgrid(*([k1]*ndim), indexing='ij')
        k2 = sum(kc**2 for kc in kvecs)
        kmag = np.sqrt(k2)
        with np.errstate(invalid='ignore', divide='ignore'):
            khat = np.array([np.where(kmag > 0, kc/kmag, 0.0) for kc in kvecs])

        mask = np.ones(self.shape)
        for kc in kvecs:
            mask *= (np.abs(kc) <= _DEALIAS*self.kmax)

        Gamma_k = Gamma_c*(k2 - k_c**2)*(kmag > k_c)          # [omega_p]
        omega_s = np.sqrt(mu*self.beta2)*kmag                  # [omega_p]

        self.k2 = xp.asarray(k2)
        self.kmag = xp.asarray(kmag)
        self.khat = xp.asarray(khat)
        self.mask = xp.asarray(mask)
        self.Gamma_k = xp.asarray(Gamma_k)
        self.lin_E = xp.asarray(-1j*1.5*k2 - Gamma_k)         # Langmuir linear operator
        self.ion_damp = xp.asarray(2*nu_s*omega_s)             # 2 Gamma_s
        self.ion_k2 = xp.asarray(mu*self.beta2*k2)            # omega_s^2
        self.src_k2 = xp.asarray(0.25*mu*k2)                   # ponderomotive source factor

        # --- State: Fourier coefficients normalised so that hat[origin] is the spatial mean ---
        self.E_hat = xp.zeros((ndim,) + self.shape, dtype=complex)
        self.nu_hat = xp.zeros(self.shape, dtype=complex)
        self.u_hat = xp.zeros(self.shape, dtype=complex)      # d nu/dt
        self.t = 0.0
        self.Q_in = 0.0
        self.Q_loss = 0.0
        self.W_start = 0.0
        self._if_dt = None

    # --- Transforms ---

    def _fft(self, a):
        axes = tuple(range(a.ndim - self.ndim, a.ndim))
        return self.xp.fft.fftn(a, axes=axes)/self.Ntot

    def _ifft(self, a):
        axes = tuple(range(a.ndim - self.ndim, a.ndim))
        return self.xp.fft.ifftn(a, axes=axes)*self.Ntot

    def _to_host(self, a):
        return a.get() if self.xp is not np else a

    def project_longitudinal(self, V_hat):
        """P_L on a vector field: khat (khat . V) for k != 0; the k = 0 vector is kept."""
        V0 = V_hat[(slice(None),) + self.origin].copy()
        out = self.khat*(self.khat*V_hat).sum(axis=0)
        out[(slice(None),) + self.origin] = V0
        return out

    # --- Drive ---

    def phase(self, t):
        """Drive phase relative to omega_p, phi(t) = int_0^t Delta dt' [rad]."""
        tc = self.t_cross
        return self.Delta0*t + 0.5*self.wdot*((t - tc)**2 - tc**2)

    def envelope(self, t):
        """Drive envelope s(t) in [0, 1]: sin^2(pi t/(2 T_on)) for t < T_on, else 1. Used
        only when use_envelope is True; a subclass may override it (and set use_envelope)."""
        if t >= self.T_on:
            return 1.0
        return np.sin(0.5*np.pi*t/self.T_on)**2

    # --- Right-hand side of the non-stiff part ---

    def _rhs(self, E_hat, nu_hat, u_hat, t):
        E = self._ifft(E_hat)
        nu = self._ifft(nu_hat).real

        nuE_hat = self.project_longitudinal(self._fft(nu[None]*E)*self.mask)
        dE = -0.5j*nuE_hat
        drive = -0.5j*self.E_DP*np.exp(-1j*self.phase(t))
        if self.use_envelope:
            drive = drive*self.envelope(t)
        dE[(0,) + self.origin] += drive

        I_hat = self._fft((E.real**2 + E.imag**2).sum(axis=0))*self.mask
        dnu = u_hat
        du = -self.ion_damp*u_hat - self.ion_k2*nu_hat - self.src_k2*I_hat
        return dE, dnu, du

    # --- Diagnostics ---

    def mode_energies(self):
        """W0, Ws [W_*] and P_in, P_loss [omega_p W_*] as host floats."""
        xp = self.xp
        E0 = self.E_hat[(slice(None),) + self.origin]
        W0 = float((xp.abs(E0)**2).sum())
        Wtot = float((xp.abs(self.E_hat)**2).sum())
        P_in, P_loss = self._powers()
        return W0, Wtot - W0, float(P_in), float(P_loss)

    def _powers(self):
        """P_in, P_loss as 0-d device arrays, so the step loop never syncs with the host."""
        xp = self.xp
        E0x = self.E_hat[(0,) + self.origin]
        P_in = self.E_DP*(xp.conj(E0x)*np.exp(-1j*self.phase(self.t))).imag
        if self.use_envelope:
            P_in = P_in*self.envelope(self.t)
        spec = (self.E_hat.real**2 + self.E_hat.imag**2).sum(axis=0)
        P_loss = 2*(self.Gamma_k*spec).sum()
        return P_in, P_loss

    def nu_rms(self):
        """Root-mean-square density perturbation <nu^2>^(1/2)."""
        return float(self.xp.sqrt((self.xp.abs(self.nu_hat)**2).sum()))

    # --- Initial conditions ---

    def seed_noise(self, Ws0: float, k_seed: float = 0.5, seed: int = 0):
        """Add random longitudinal sidebands with total energy Ws0 [W_*] at 0 < k < k_seed.

        Seeding is restricted to the dealiasing band: modes outside it never couple, and seeding
        them broke plasmon-number conservation at the 1e-6 level (1e-12 inside the band).
        """
        if not (np.isfinite(Ws0) and Ws0 >= 0):
            raise ValueError(f'Ws0 must be non-negative and finite; got {Ws0}')
        if Ws0 == 0:
            return

        xp = self.xp
        rng = np.random.default_rng(seed)
        amp = rng.normal(size=self.shape) + 1j*rng.normal(size=self.shape)
        amp = xp.asarray(amp)*(self.kmag > 0)*(self.kmag < k_seed)*self.mask
        norm = float((xp.abs(amp)**2).sum())
        if norm == 0:
            raise ValueError(f'no modes with 0 < k < {k_seed}/lambda_De inside the dealiasing '
                             f'band; raise k_seed or L (= {self.L} lambda_De)')
        amp *= np.sqrt(Ws0/norm)
        self.E_hat += self.khat*amp[None]

    # --- Stepping ---

    def step(self, dt: float):
        """Advance one integrating-factor RK4 step of length dt [1/omega_p]."""
        if self._if_dt != dt:
            self._eh = self.xp.exp(self.lin_E*0.5*dt)
            self._e1 = self._eh*self._eh
            self._if_dt = dt
        eh, e1 = self._eh, self._e1
        E, nu, u, t = self.E_hat, self.nu_hat, self.u_hat, self.t

        a1, b1, c1 = self._rhs(E, nu, u, t)
        a1, b1, c1 = dt*a1, dt*b1, dt*c1

        a2, b2, c2 = self._rhs(eh*(E + 0.5*a1), nu + 0.5*b1, u + 0.5*c1, t + 0.5*dt)
        a2, b2, c2 = dt*a2, dt*b2, dt*c2

        a3, b3, c3 = self._rhs(eh*E + 0.5*a2, nu + 0.5*b2, u + 0.5*c2, t + 0.5*dt)
        a3, b3, c3 = dt*a3, dt*b3, dt*c3

        a4, b4, c4 = self._rhs(e1*E + eh*a3, nu + b3, u + c3, t + dt)
        a4, b4, c4 = dt*a4, dt*b4, dt*c4

        self.E_hat = e1*E + (e1*a1 + 2*eh*(a2 + a3) + a4)/6
        self.nu_hat = nu + (b1 + 2*b2 + 2*b3 + b4)/6
        self.u_hat = u + (c1 + 2*c2 + 2*c3 + c4)/6
        self.t = t + dt

    def run(self, t_end: float, dt: float, diag_every: int = 10, snap_every: int = 0,
            snap_N: int = 256, progress_every: int = 0) -> dict:
        """Advance to t_end and return diagnostic time series.

        Parameters
        ----------
        t_end : float
            Final time [1/omega_p]; must be after the current time.
        dt : float
            Time step [1/omega_p].
        diag_every : int
            Steps between diagnostic rows.
        snap_every : int
            Steps between |E|^2 and nu snapshots (0 = none).
        snap_N : int
            Snapshot grid points per dimension (strided, not averaged).
        progress_every : int
            Steps between progress lines (0 = silent).

        Returns
        -------
        out : dict
            Arrays keyed by 't', 'W0', 'Ws', 'P_in', 'P_loss', 'Q_in', 'Q_loss', 'budget_err',
            'nu_rms', plus 'snap_t', 'snap_I', 'snap_nu' when snapshots were taken.
            Q_in, Q_loss are trapezoid integrals of P_in, P_loss over every step;
            budget_err = (W - W_start) - (Q_in - Q_loss).

        Raises
        ------
        FloatingPointError
            If the energy becomes non-finite (reduce dt).
        """
        if not (np.isfinite(dt) and dt > 0):
            raise ValueError(f'dt must be positive and finite; got {dt}')
        nsteps = int(round((t_end - self.t)/dt))
        if nsteps <= 0:
            raise ValueError(f't_end = {t_end} is not after t = {self.t} [1/omega_p]')

        xp = self.xp
        diag = {key: [] for key in self.diag_keys}
        snaps = {'t': [], 'I': [], 'nu': []}

        if self.t == 0:
            self.W_start = sum(self.mode_energies()[:2])
        Q_in_d = xp.asarray(self.Q_in)
        Q_loss_d = xp.asarray(self.Q_loss)
        P_in, P_loss = self._powers()
        W0 = Ws = np.nan
        wall0 = time.time()

        for i in range(nsteps):
            self.step(dt)
            P_in_new, P_loss_new = self._powers()
            Q_in_d += 0.5*dt*(P_in + P_in_new)
            Q_loss_d += 0.5*dt*(P_loss + P_loss_new)
            P_in, P_loss = P_in_new, P_loss_new

            if (i + 1) % diag_every == 0 or i == nsteps - 1:
                self.Q_in, self.Q_loss = float(Q_in_d), float(Q_loss_d)
                W0, Ws, P_in_f, P_loss_f = self.mode_energies()
                if not np.isfinite(W0 + Ws):
                    raise FloatingPointError(f'non-finite energy at t = {self.t:.3f}/omega_p; '
                                             f'reduce dt (= {dt})')
                budget_err = (W0 + Ws - self.W_start) - (self.Q_in - self.Q_loss)
                row = (self.t, W0, Ws, P_in_f, P_loss_f, self.Q_in, self.Q_loss, budget_err,
                       self.nu_rms()) + self._extra_diag()
                for key, val in zip(self.diag_keys, row):
                    diag[key].append(val)

            if snap_every and (i + 1) % snap_every == 0:
                self._snapshot(snaps, snap_N)

            if progress_every and (i + 1) % progress_every == 0:
                rate = (i + 1)/(time.time() - wall0)
                print(f'  t = {self.t:11.1f}  W0 = {W0:.3e}  Ws = {Ws:.3e}  '
                      f'Q_in = {self.Q_in:.3e}  [{rate:.0f} steps/s]', flush=True)

        self.Q_in, self.Q_loss = float(Q_in_d), float(Q_loss_d)
        out = {key: np.array(val) for key, val in diag.items()}
        out['snap_t'] = np.array(snaps['t'])
        if snaps['I']:
            out['snap_I'] = np.array(snaps['I'])
            out['snap_nu'] = np.array(snaps['nu'])
        return out

    def _snapshot(self, snaps, snap_N):
        """Append |E|^2 [W_*] and nu on a strided grid."""
        stride = max(1, self.N//snap_N)
        sl = (slice(None, None, stride),)*self.ndim
        E = self._ifft(self.E_hat)
        I = (E.real**2 + E.imag**2).sum(axis=0)
        nu = self._ifft(self.nu_hat).real
        snaps['t'].append(self.t)
        snaps['I'].append(self._to_host(I[sl]).astype(np.float32))
        snaps['nu'].append(self._to_host(nu[sl]).astype(np.float32))

    # --- Checkpointing ---

    def save_state(self, path):
        """Write the field state and energy accumulators to an .npz checkpoint."""
        savez_atomic(path, E_hat=self._to_host(self.E_hat), nu_hat=self._to_host(self.nu_hat),
                     u_hat=self._to_host(self.u_hat), t=self.t, Q_in=self.Q_in,
                     Q_loss=self.Q_loss, W_start=self.W_start, **self._extra_state())

    # --- Hooks for subclasses (HeatedZakharov): extra diagnostics and checkpoint entries ---

    diag_keys = DIAG_KEYS

    def _extra_diag(self):
        """Values appended to each diagnostic row, one per key in diag_keys[len(DIAG_KEYS):]."""
        return ()

    def _extra_state(self):
        """Extra arrays written by save_state."""
        return {}

    def load_state(self, path):
        """Restore a checkpoint written by save_state on the same grid."""
        data = np.load(path)
        if data['E_hat'].shape != self.E_hat.shape:
            raise ValueError(f'checkpoint grid {data["E_hat"].shape} does not match '
                             f'{self.E_hat.shape}')
        xp = self.xp
        self.E_hat = xp.asarray(data['E_hat'])
        self.nu_hat = xp.asarray(data['nu_hat'])
        self.u_hat = xp.asarray(data['u_hat'])
        self.t = float(data['t'])
        self.Q_in = float(data['Q_in'])
        self.Q_loss = float(data['Q_loss'])
        self.W_start = float(data['W_start'])


# ---------------------------------------------------------------------------
#  Heated plasma: temperature that follows the absorbed energy
# ---------------------------------------------------------------------------

class HeatedZakharov(DrivenZakharov):
    """Driven Zakharov model whose temperature rises with the dissipated energy.

    The plasma temperature is T = theta T0, with T_i/T_e fixed (collisional equilibration).
    All quantities stay in the units of the initial temperature T0: x [lambda_De0],
    t [1/omega_p], |E|^2 [W_*0 = n0 T0/2], E_DP = v_q^D/v_th0. A physical field and a physical
    drive therefore keep their values as the plasma heats, and theta enters only the
    temperature-dependent coefficients, each a function of k lambda_De = k theta^(1/2):

        Langmuir dispersion       (3/2) theta k^2
        Landau damping            Gamma_c (theta k^2 - k_c^2) Theta(theta k^2 - k_c^2)
        ion-acoustic frequency    omega_s = (mu beta^2 theta)^(1/2) k,  damping nu_s omega_s
        collisional damping       nu_ei/2 = (nu_ei0/2) theta^(-3/2), on every Langmuir mode,
                                  k = 0 included (it is not part of the base model)
        relativistic shift        omega_p,eff = omega_p (1 - (5/4) T/m_e c^2): heating lowers every
                                  Langmuir frequency by rel_shift (theta - theta_ref) [omega_p],
                                  with rel_shift = (5/4) T0/m_e c^2 and theta_ref = 1 by default.
                                  The part at theta_ref is absorbed into the definition of the
                                  resonance; only the change detunes. Since the drive's detuning
                                  is Delta = omega_A - omega_p, heating raises the effective
                                  detuning, in the direction of the cosmological sweep.

    Switching the shift on mid-run (review/run_self_limited.py): set_shift(rel_shift, theta_ref)
    sets both and rebuilds the operators at the current theta, so the shift starts from zero at
    theta = theta_ref. The checkpoint stores theta_ref and rel_shift only when they differ from
    1 and from the constructor's rel_shift, so default runs write the same checkpoints as before
    and load_state restores a switched shift.

    The ponderomotive coupling is independent of temperature in these units.

    Heat balance, per step (explicit Euler; theta changes slowly):

        C dtheta/dt = P_loss - C nu_r (theta - 1)

    where P_loss [omega_p W_*0] is all Langmuir damping, C [W_*0] the heat capacity and nu_r
    [omega_p] a relaxation of theta towards 1 (Compton coupling to the photons). For a fully
    ionised hydrogen plasma with three degrees of freedom per particle, C = 6 W_*0; smaller C
    heats the plasma faster for the same absorbed energy (a stress test). Q_cool [W_*0] is the
    energy removed by the relaxation, so that C (theta - 1) = int P_loss dt - Q_cool up to the
    Euler error.

    The operators are rebuilt when theta has moved by more than theta_tol (relative) since the
    last rebuild. With the defaults (C = inf, nu_r = 0, nu_ei0 = 0) theta stays 1 and the model
    is the base model, step for step.

    Extra diagnostics: 'theta', 'Q_cool'.
    """

    diag_keys = DIAG_KEYS + ('theta', 'Q_cool')

    def __init__(self, *args, heat_capacity: float = np.inf, relax_rate: float = 0.0,
                 nu_ei0: float = 0.0, rel_shift: float = 0.0, theta_tol: float = 1e-3,
                 theta_ref: float = 1.0, **kwargs):
        super().__init__(*args, **kwargs)
        if not (heat_capacity > 0):
            raise ValueError(f'heat_capacity must be positive (inf = no heating) [W_*]; '
                             f'got {heat_capacity}')
        for name, val in (('relax_rate', relax_rate), ('nu_ei0', nu_ei0), ('rel_shift', rel_shift),
                          ('theta_tol', theta_tol)):
            if not (np.isfinite(val) and val >= 0):
                raise ValueError(f'{name} must be non-negative and finite; got {val}')
        if not (np.isfinite(theta_ref) and theta_ref > 0):
            raise ValueError(f'theta_ref must be positive and finite; got {theta_ref}')
        self.heat_capacity = heat_capacity               # [W_*0]
        self.relax_rate = relax_rate                     # [omega_p]
        self.nu_ei0 = nu_ei0                             # [omega_p], at theta = 1
        self.rel_shift = rel_shift                       # [omega_p] per unit (theta - theta_ref)
        self.theta_ref = theta_ref                       # theta at which the shift is zero
        self._rel_shift0 = rel_shift                     # constructor value (checkpoint rule)
        self.theta_tol = theta_tol
        self.Q_cool = 0.0                                # [W_*0]
        self.theta = self._theta_ops = 1.0
        if nu_ei0 > 0 or (rel_shift > 0 and theta_ref != 1.0):  # else keep the base operators
            self._set_theta(1.0)

    def _set_theta(self, theta):
        """Set theta = T/T0 and rebuild the temperature-dependent operators."""
        if not (np.isfinite(theta) and theta > 0):
            raise FloatingPointError(f'temperature theta = {theta} at t = {self.t}/omega_p')
        self.theta = self._theta_ops = theta
        k2, kmag = self.k2, self.kmag
        gamma_ei = 0.5*self.nu_ei0*theta**-1.5                       # [omega_p]
        self.Gamma_k = self.Gamma_c*(theta*k2 - self.k_c**2)*(theta*k2 > self.k_c**2)
        if gamma_ei > 0:
            self.Gamma_k = self.Gamma_k + gamma_ei
        omega_s = np.sqrt(self.mu*self.beta2*theta)*kmag                # [omega_p]
        self.lin_E = -1j*1.5*theta*k2 - self.Gamma_k
        if self.rel_shift > 0:
            self.lin_E = self.lin_E + 1j*self.rel_shift*(theta - self.theta_ref)  # omega_p,eff
        self.ion_damp = 2*self.nu_s*omega_s
        self.ion_k2 = self.mu*self.beta2*theta*k2
        self._if_dt = None                                              # integrating factor

    def set_shift(self, rel_shift: float, theta_ref: float | None = None):
        """Switch the relativistic shift to rel_shift [omega_p] per unit (theta - theta_ref),
        zero at theta_ref (default: the current theta), and rebuild the operators now."""
        theta_ref = self.theta if theta_ref is None else theta_ref
        if not (np.isfinite(rel_shift) and rel_shift >= 0):
            raise ValueError(f'rel_shift must be non-negative and finite; got {rel_shift}')
        if not (np.isfinite(theta_ref) and theta_ref > 0):
            raise ValueError(f'theta_ref must be positive and finite; got {theta_ref}')
        self.rel_shift, self.theta_ref = rel_shift, theta_ref
        self._set_theta(self.theta)

    @property
    def _heats(self):
        return np.isfinite(self.heat_capacity) or self.relax_rate > 0

    def step(self, dt: float):
        """One RK4 step, then the heat balance for theta (see the class docstring)."""
        if not self._heats:
            super().step(dt)
            return
        P_loss = float(self._powers()[1])                               # [omega_p W_*0]
        super().step(dt)
        C = self.heat_capacity
        heat = dt*P_loss/C if np.isfinite(C) else 0.0
        cool = dt*self.relax_rate*(self.theta - 1)
        if np.isfinite(C):
            self.Q_cool += C*cool
        theta = self.theta + heat - cool
        if abs(theta/self._theta_ops - 1) > self.theta_tol:
            self._set_theta(theta)
        else:
            self.theta = theta

    def _extra_diag(self):
        return (self.theta, self.Q_cool)

    def _extra_state(self):
        extra = {'theta': self.theta, 'Q_cool': self.Q_cool}
        if self.theta_ref != 1.0 or self.rel_shift != self._rel_shift0:   # shift switched
            extra.update(theta_ref=self.theta_ref, rel_shift=self.rel_shift)
        return extra

    def load_state(self, path):
        """Restore a checkpoint, including theta and Q_cool when present, and a switched
        shift (theta_ref, rel_shift) when the checkpoint stores one."""
        super().load_state(path)
        data = np.load(path)
        if 'theta_ref' in data:
            self.rel_shift = float(data['rel_shift'])
            self.theta_ref = float(data['theta_ref'])
        if 'theta' in data:
            self.Q_cool = float(data['Q_cool'])
            self._set_theta(float(data['theta']))

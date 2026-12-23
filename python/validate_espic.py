"""
Validation of the 2D electrostatic PIC (espic.py) before the swept-resonance production run,
and checks of its numerical settings.

Workflow (the stages listed in STAGES run in this order):
  'tests'
    V1  Langmuir waves: displace electrons by delta n/n0 = -alpha cos(k x) and fit the decaying
        oscillation of rho_k. Compare with the kinetic dispersion relation (Landau):
        k lambda_De = 0.4: omega = 1.2850, gamma = 0.0661;  0.5: omega = 1.4156, gamma = 0.1533.
    V2  Uniform-mode frequency: free k = 0 oscillation against Omega_res = (2/dt) asin(dt
        sqrt(1 + m_e/m_i)/2). The swept drive is centred on Omega_res, so the error must be
        small compared with the linewidth |zeta| = 1.26e-3 at E_DP = 3e-4.
    V3  Uniform-mode damping by numerical collisions, at the candidate ppc. Must be small
        compared with |zeta|, or PIC collisionality broadens the line by itself.
    V4  Numerical heating: undriven energy drift, extrapolated over the production sweep
        (T = 1.6e5/omega_pe), against the electron thermal energy 2 W_* (2V). Q_in is measured
        from the drive's work, so heating matters only through the plasma state it changes.
    V5  Stage I: on-resonance drive, W0 = E_DP^2 (1 - exp(-gamma t))^2/(4 gamma^2) before any
        instability, with gamma the V3 damping of the same grid (-> E_DP^2 t^2/4 as gamma -> 0).
        The test is on Q_in, the drive's work: W0 also loses the part that PIC collisions
        thermalize (~2x the free-oscillation gamma, scan 2026-12-05) and is only reported. A
        driven oscillator carries an O(E_DP/A) oscillation at 2 omega, so compare period
        averages.
  'filters'     For each Poisson filter in FILTERS (espic.POISSON_FILTERS), on the first grid
                of GRIDS: the V2-V4 run over T_HEAT (heating rate, uniform-mode frequency
                error and damping) and the V1 runs (Landau frequency and damping errors at
                k lambda_De = 0.4, 0.5). This is the scan of 2026-12-05 that chose 'comp_pi3'.
  'grid'        The V2-V4 run over T_HEAT on the grids of GRID_CHECK with the default filter:
                heating at dx = 2 against dx = 1.
  'thermostat'  On-resonance drive E_DP_THERMO to T_THERMO (the V5 run, ten times longer;
                the pump should break up and heat the electrons within that time) with the
                electron thermostat (cool_every = COOL_EVERY) and without it. With it the
                electron thermal energy should return to its target at every application
                and the budget with Q_cool should close; without it K_e should rise.
  'thinbox'     Quasi-1D box of NY_THIN cells along y (the geometry of the HHS1D case of
                run_espic.py): the V1 Landau runs with the same number of particles, and the
                V5 driven run, on which the change of v_y must be the same for all electrons
                (the uniform E_0y oscillation), E_y and the y-variation of E_x must vanish,
                Q_in must follow E_DP^2 t^2/4 and the budget must close.
The last four stages are measurements: they report numbers and set no pass/fail flag.
STAGES can be set from the environment, e.g. ESP_STAGES=thinbox.

Units: x [lambda_De], t [1/omega_pe], energies [W_*], frequencies and damping rates [omega_pe],
heating rates [W_* omega_pe].

Output:
  a table on stdout
  OUT_TESTS     stage 'tests': measured values, tolerances, pass flags and the series behind
                them (Landau decay with its fit, uniform-mode envelope, heating drift, V5)
  OUT_NUMERICS  the other stages, one entry each under 'stages'; a stage that is not run keeps
                the entry of an earlier run
Raises RuntimeError listing the failed V1-V5 checks and the stages that crashed, after the
files are written. V1-V4 run per grid (dx, ppc), which sets the production resolution and
particle count.
"""

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import cupy as cp
from espic import ESPIC2D, POISSON_FILTERS


# ---- configuration --------------------------------------------------
# Stages to run ('tests' is V1-V5); a job script may override them with ESP_STAGES
# (comma-separated).
STAGES = tuple((os.environ.get('ESP_STAGES')
                or 'tests,filters,grid,thermostat,thinbox').split(','))

DT = 0.1                      # [1/omega_pe]
# mode m in L = 62.83: (omega, gamma, end of fit window [1/omega_pe], omega tolerance). The
# k = 0.5 wave is gone in ~3 periods, so its zero-crossing frequency is good to only ~3%.
LANDAU = {4: (1.2850, 0.0661, 40.0, 0.02), 5: (1.4156, 0.1533, 18.0, 0.03)}
L_LANDAU, PPC_LANDAU, ALPHA = 2*np.pi*4/0.4, 1000, 0.02
TOL_GAMMA = 0.20                                       # relative

L_K0 = 128.0                  # box for V2-V4 [lambda_De]
GRIDS = ((1.0, 256),)                                  # (dx [lambda_De], ppc); dx = 2 heats
E0_FREE = 3e-2                # initial uniform field for V2/V3, W0 = 9e-4 W_*
T_K0 = 3000.0                 # [1/omega_pe]
TOL_FREQ = 1e-4               # relative frequency error allowed in V2
zeta_prod = 1.264e-3          # production linewidth [omega_pe]
DAMP_FRAC = 0.1               # V3: amplitude damping < DAMP_FRAC |zeta|

T_PROD, Q_LIN_PROD = 1.6e5, 1.414                      # [1/omega_pe], [W_*]
K_TH = 2.0                    # electron thermal energy, 2V [W_*]
HEAT_FRAC = 0.10              # V4: drift over T_PROD < HEAT_FRAC K_TH

E_DP_STAGE1, T_STAGE1 = 3e-3, 300.0                   # W0(T_STAGE1) = 0.2 W_*
T_STAGE1_FIT = 100.0          # start of the period-averaged comparison [1/omega_pe]
TOL_STAGE1 = 0.01

# Numerical-settings stages. T_HEAT and SEED_HEAT are those of the 2026-12-05 filter scan.
FILTERS = ('binom', 'raw', 'comp_pi3', 'comp_pi2', 'comp_2pi3', 'cut_pi3')
T_HEAT, SEED_HEAT = 1500.0, 21                         # [1/omega_pe]
# (dx [lambda_De], ppc), the first is the reference. (2, 1024) has the particles per
# lambda_De^2 of (1, 256), so it separates the grid spacing from the particle noise.
GRID_CHECK = ((1.0, 256), (2.0, 256), (2.0, 1024))
E_DP_THERMO, T_THERMO, SEED_THERMO = 3e-3, 3000.0, 30   # drive and seed of V5
COOL_EVERY = 100              # thermostat period [steps], as in the production runs
# Steps between diagnostic rows of the thermostat runs. A row holds the kinetic energy of its
# step and Q_cool after it; with DIAG_THERMO > 1 dividing COOL_EVERY no row falls on a step
# that ends with a rescaling, so every row's budget is consistent.
DIAG_THERMO = 50

NY_THIN = 4                   # cells along y of the quasi-1D box, as HHS1D in run_espic.py
PPC_THIN = 8192               # its particles per cell on the L_K0 box: the V5 particle number

N_HEAD = 2000                 # steps of the raw uniform-mode series stored for the figure
N_STAGE1_SERIES = 10          # V5: steps between stored period averages

OUT_DIR = HERE.parent / 'data' / 'validation'
OUT_TESTS = OUT_DIR / 'espic_validation.json'
OUT_NUMERICS = OUT_DIR / 'espic_numerics.json'
K0_KEYS = ('t', 'W0', 'U_grid', 'K_e', 'K_i', 'Q_in', 'Q_cool', 'budget_err')
UNITS = ('x [lambda_De], t [1/omega_pe], energies [W_*], frequencies and damping rates '
         '[omega_pe], heating rates [W_* omega_pe]')

ALL_STAGES = ('tests', 'filters', 'grid', 'thermostat', 'thinbox')
unknown = [stage for stage in STAGES if stage not in ALL_STAGES]
if unknown:
    raise ValueError(f'unknown stages {unknown}; choose from {ALL_STAGES}')
unknown = [name for name in FILTERS if name not in POISSON_FILTERS]
if unknown:
    raise ValueError(f'unknown filters {unknown}; choose from {POISSON_FILTERS}')
if DIAG_THERMO < 2 or COOL_EVERY % DIAG_THERMO:
    raise ValueError(f'DIAG_THERMO = {DIAG_THERMO} must be > 1 and divide COOL_EVERY = '
                     f'{COOL_EVERY}')


# ---- helpers --------------------------------------------------------
def jsonable(obj):
    """Copy of obj with numpy arrays and scalars replaced by lists and Python numbers."""
    if isinstance(obj, dict):
        return {str(key): jsonable(val) for key, val in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(val) for val in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    return obj


def write_json(path, record):
    """Write record to path through a temporary file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    with open(tmp, 'w') as f:
        json.dump(jsonable(record), f, indent=1)
    os.replace(tmp, path)


def update_numerics(stage, record):
    """Put record under 'stages'[stage] of OUT_NUMERICS, keeping the other stages' entries."""
    numerics = {}
    if OUT_NUMERICS.exists():
        try:
            with open(OUT_NUMERICS) as f:
                numerics = json.load(f)
        except json.JSONDecodeError as exc:
            print(f'  {OUT_NUMERICS.name} unreadable ({exc}); starting a new file', flush=True)
    numerics['script'] = 'validate_espic.py'
    numerics['units'] = UNITS
    numerics.setdefault('stages', {})[stage] = record
    write_json(OUT_NUMERICS, numerics)


def stamp():
    """Date, Slurm job and host of this run, for the output records."""
    return {'date': time.strftime('%Y-%m-%d %H:%M:%S'),
            'job_id': os.environ.get('SLURM_JOB_ID', ''), 'host': os.uname().nodename}


def fit_damped(t, y, t_lo, t_hi=np.inf):
    """Frequency and amplitude damping rate of a decaying oscillation y(t) for t_lo < t < t_hi,
    from zero crossings (frequency) and a log-linear fit to the half-period peaks (damping).
    Also returns the fit: peak times 't_pk', 'peaks' and 'lnA0', with envelope
    exp(lnA0 - gamma t)."""
    sel = (t > t_lo) & (t < t_hi)
    t, y = t[sel], y[sel]
    cross = np.nonzero(np.diff(np.sign(y)) != 0)[0]
    tz = t[cross] - y[cross]*(t[cross + 1] - t[cross])/(y[cross + 1] - y[cross])
    omega = np.pi/np.mean(np.diff(tz))
    peaks = [np.abs(y[a:b]).max() for a, b in zip(cross[:-1], cross[1:])]
    t_pk = 0.5*(tz[:-1] + tz[1:])
    slope, lnA0 = np.polyfit(t_pk, np.log(peaks), 1)
    gamma = -slope
    return omega, gamma, {'t_pk': t_pk, 'peaks': np.array(peaks), 'lnA0': lnA0}


def run_k0(dx, ppc, E0x, E_DP, t_end, seed, diag_every=50, sort_every=0,
           poisson_filter='comp_pi3', Ny=None):
    """Uniform-mode run on the V2-V4 box (Ny cells along y, None = square); returns times,
    E0x series and the diagnostics."""
    pic = ESPIC2D(int(round(L_K0/dx)), L_K0, ppc, E_DP=E_DP, dt=DT, seed=seed,
                  sort_every=sort_every, poisson_filter=poisson_filter, Ny=Ny)
    pic.set_uniform_field(E0x)
    t, e0 = [], []
    out = {key: [] for key in K0_KEYS}
    n_steps = int(round(t_end/DT))
    for i in range(n_steps):
        t.append(pic.t)
        e0.append(pic.E0[0])
        d = pic.step(diag=(i % diag_every == 0))
        if d is not None:
            for key in out:
                out[key].append(d[key])
    return pic, np.array(t), np.array(e0), {k: np.array(v) for k, v in out.items()}


def landau_run(dx, mode, t_hi, poisson_filter='comp_pi3', Ny=None, ppc=PPC_LANDAU):
    """V1 run: decay of the Langmuir wave of box harmonic `mode` (k = 2 pi mode/L_LANDAU).

    Returns
    -------
    run : dict
        'omega', 'gamma' [omega_pe] from fit_damped for t > 2; the series 't', 'rho_k' (cosine
        amplitude of (n_i - n_e)/n0 at k, = ALPHA at t = 0) and 'U_k' = rho_k^2/(2 k^2), the
        field energy of that standing wave [W_*]; the fit 't_pk', 'peaks', 'lnA0' in the
        units of rho_k; 'k', 'dx', 'N'.
    """
    pic = ESPIC2D(int(round(L_LANDAU/dx)), L_LANDAU, ppc, E_DP=0.0, dt=DT,
                  seed=10 + mode, poisson_filter=poisson_filter, Ny=Ny)
    pic.perturb_electrons(ALPHA, mode)
    t, rk = [], []
    while pic.t < t_hi:
        _, _, rho = pic.grid_field()
        t.append(pic.t)
        rk.append(float(cp.fft.fft2(rho)[mode, 0].real))
        pic.step()
    omega, gamma, fit = fit_damped(np.array(t), np.array(rk), 2.0)

    k = 2*np.pi*mode/L_LANDAU
    norm = 2/(pic.N*pic.Ny)                                    # FFT sum -> cosine amplitude
    rho_k = norm*np.array(rk)
    run = {'omega': omega, 'gamma': gamma, 'k': k, 'mode': mode, 'dx': pic.dx, 'N': pic.N,
           'ppc': ppc, 'Ny': pic.Ny, 't': np.array(t), 'rho_k': rho_k, 'U_k': rho_k**2/(2*k**2),
           't_fit_min': 2.0, 't_pk': fit['t_pk'], 'peaks': norm*fit['peaks'],
           'lnA0': fit['lnA0'] + np.log(norm)}
    del pic
    return run


def k0_measure(dx, ppc, t_end, seed, poisson_filter='comp_pi3'):
    """V2-V4 run: free uniform-mode oscillation of an undriven plasma for t_end.

    Returns
    -------
    run : dict
        'omega', 'Omega_res', 'gamma' [omega_pe] and 'freq_err' = omega/Omega_res - 1 from
        fit_damped for t > 10; 'heat_rate' [W_* omega_pe] and 'heat_offset' [W_*], the linear
        fit of budget_err for t > 50; 'ns' [ns per particle-step]; the series 't',
        'budget_err', 'K_e'; the envelope fit 't_pk', 'peaks', 'lnA0' of E0x; the first
        N_HEAD steps 't_head', 'E0x_head'.
    """
    t0 = time.perf_counter()
    pic, t, e0, out = run_k0(dx, ppc, E0_FREE, 0.0, t_end, seed=seed,
                             poisson_filter=poisson_filter)
    wall = time.perf_counter() - t0
    omega, gamma, fit = fit_damped(t, e0, 10.0)
    freq_err = omega/pic.Omega_res - 1
    late = out['t'] > 50
    rate, offset = np.polyfit(out['t'][late], out['budget_err'][late], 1)
    ns = wall/(t_end/DT)/(2*pic.n_part)*1e9

    run = {'dx': dx, 'ppc': ppc, 'N': pic.N, 'L': L_K0, 't_end': t_end, 'seed': seed,
           'poisson_filter': pic.poisson_filter, 'omega': omega, 'Omega_res': pic.Omega_res,
           'freq_err': freq_err, 'gamma': gamma, 'heat_rate': rate, 'heat_offset': offset,
           'ns': ns, 't': out['t'], 'budget_err': out['budget_err'], 'K_e': out['K_e'],
           't_pk': fit['t_pk'], 'peaks': fit['peaks'], 'lnA0': fit['lnA0'],
           't_head': t[:N_HEAD], 'E0x_head': e0[:N_HEAD]}
    del pic
    return run


def pick(run, keys):
    """Sub-dict of run with the given keys."""
    return {key: run[key] for key in keys}


# ---- stage 'tests': V1-V5 -------------------------------------------
def stage_tests():
    """V1-V5. Returns the record for OUT_TESTS and the list of failed checks."""
    failures = []
    tests = {}

    # --- V1: Langmuir dispersion and Landau damping ---
    cases = []
    for dx, _ in GRIDS:
        for mode, (omega_th, gamma_th, t_hi, tol_omega) in LANDAU.items():
            run = landau_run(dx, mode, t_hi)
            omega, gamma = run['omega'], run['gamma']
            k = 2*np.pi*mode/L_LANDAU
            ok = abs(omega/omega_th - 1) < tol_omega and abs(gamma/gamma_th - 1) < TOL_GAMMA
            print(f'V1 dx = {run["dx"]:.2f}, k = {k:.2f}: omega = {omega:.4f} ({omega_th}), '
                  f'gamma = {gamma:.4f} ({gamma_th})  {"ok" if ok else "FAIL"}', flush=True)
            if not ok:
                failures.append(f'V1 dx = {dx:g} k = {k:.2f}')
            cases.append({**run, 'omega_th': omega_th, 'gamma_th': gamma_th,
                          'omega_err': omega/omega_th - 1, 'gamma_err': gamma/gamma_th - 1,
                          'tol_omega': tol_omega, 'tol_gamma': TOL_GAMMA, 'passed': ok})
    tests['V1'] = {'name': 'V1 Langmuir dispersion and Landau damping',
                   'passed': all(case['passed'] for case in cases),
                   'tolerance': {'omega': {f'{2*np.pi*mode/L_LANDAU:.2f}': val[3]
                                           for mode, val in LANDAU.items()},
                                 'gamma': TOL_GAMMA},
                   'cases': cases}

    # --- V2-V4: uniform mode and heating, per grid ---
    gamma_k0 = {}
    cases = {'V2': [], 'V3': [], 'V4': []}
    for dx, ppc in GRIDS:
        run = k0_measure(dx, ppc, T_K0, seed=20 + ppc)
        omega, gamma, freq_err = run['omega'], run['gamma'], run['freq_err']
        gamma_k0[(dx, ppc)] = gamma
        rate = run['heat_rate']
        heat = rate*T_PROD
        ns = run['ns']
        tag = f'dx = {dx:g}, ppc = {ppc}'

        ok2 = abs(freq_err) < TOL_FREQ
        ok3 = gamma < DAMP_FRAC*zeta_prod
        ok4 = abs(heat) < HEAT_FRAC*K_TH
        print(f'V2 {tag}: Omega = {omega:.7f} vs {run["Omega_res"]:.7f} '
              f'(err {freq_err:+.1e}; |zeta| = {zeta_prod:.1e})  {"ok" if ok2 else "FAIL"}',
              flush=True)
        print(f'V3 {tag}: uniform-mode damping {gamma:.2e} omega_pe '
              f'({gamma/zeta_prod:.2f} |zeta|)  {"ok" if ok3 else "FAIL"}', flush=True)
        print(f'V4 {tag}: drift {rate:.2e} W_* omega_pe -> {heat:.3f} W_* over T_prod '
              f'({heat/K_TH:.1%} of thermal, {heat/Q_LIN_PROD:.1%} of Q_lin)  '
              f'{"ok" if ok4 else "FAIL"}   [{ns:.2f} ns/particle-step]', flush=True)
        for name, ok in (('V2', ok2), ('V3', ok3), ('V4', ok4)):
            if not ok:
                failures.append(f'{name} {tag}')

        grid = pick(run, ('dx', 'ppc', 'N', 'L', 't_end', 'seed'))
        cases['V2'].append({**grid, **pick(run, ('omega', 'Omega_res', 'freq_err', 't_head',
                                                 'E0x_head')), 'passed': ok2})
        cases['V3'].append({**grid, **pick(run, ('gamma', 't_pk', 'peaks', 'lnA0')),
                            'gamma_over_zeta': gamma/zeta_prod, 'passed': ok3})
        cases['V4'].append({**grid, **pick(run, ('heat_rate', 'heat_offset', 't', 'budget_err',
                                                 'K_e')),
                            'heat_T_prod': heat, 'heat_over_K_th': heat/K_TH,
                            'heat_over_Q_lin': heat/Q_LIN_PROD, 't_fit_min': 50.0,
                            'ns_per_particle_step': ns, 'passed': ok4})
    for key, name, tol in (('V2', 'V2 uniform-mode frequency', TOL_FREQ),
                           ('V3', 'V3 uniform-mode damping', DAMP_FRAC*zeta_prod),
                           ('V4', 'V4 numerical heating over T_PROD', HEAT_FRAC*K_TH)):
        tests[key] = {'name': name, 'passed': all(case['passed'] for case in cases[key]),
                      'tolerance': tol, 'cases': cases[key]}

    # --- V5: Stage I growth on resonance (period-averaged) ---
    gamma = max(gamma_k0[GRIDS[0]], 1e-12)
    pic, t, e0, out = run_k0(*GRIDS[0], 0.0, E_DP_STAGE1, T_STAGE1, seed=30, diag_every=1)
    n_per = int(round(2*np.pi/DT))
    law = E_DP_STAGE1**2*(1 - np.exp(-gamma*out['t']))**2/(4*gamma**2)
    box = np.ones(n_per)/n_per
    law_avg = np.convolve(law, box, mode='valid')
    t_avg = out['t'][n_per//2:n_per//2 + len(law_avg)]
    late = t_avg > T_STAGE1_FIT
    Q_avg = np.convolve(out['Q_in'], box, mode='valid')
    W0_avg = np.convolve(out['W0'], box, mode='valid')
    ratio_Q = (Q_avg/law_avg)[late]
    ratio_W = (W0_avg/law_avg)[late]
    ok5 = np.all(np.abs(ratio_Q - 1) < TOL_STAGE1)
    print(f'V5: <Q_in>/<damped law> = {ratio_Q.min():.4f}..{ratio_Q.max():.4f}, <W0>/<law> = '
          f'{ratio_W.min():.4f}..{ratio_W.max():.4f} (t > {T_STAGE1_FIT:g}, '
          f'gamma = {gamma:.2e})  {"ok" if ok5 else "FAIL"}', flush=True)
    if not ok5:
        failures.append('V5')
    sub = slice(None, None, N_STAGE1_SERIES)
    tests['V5'] = {'name': 'V5 Stage I drive work', 'passed': ok5, 'tolerance': TOL_STAGE1,
                   'E_DP': E_DP_STAGE1, 'gamma': gamma, 't_fit_min': T_STAGE1_FIT,
                   'dx': GRIDS[0][0], 'ppc': GRIDS[0][1], 'N': pic.N, 'L': L_K0,
                   'ratio_Q_min': ratio_Q.min(), 'ratio_Q_max': ratio_Q.max(),
                   'ratio_W_min': ratio_W.min(), 'ratio_W_max': ratio_W.max(),
                   't': t_avg[sub], 'Q_in_avg': Q_avg[sub], 'W0_avg': W0_avg[sub],
                   'law_avg': law_avg[sub]}
    del pic

    config = {'DT': DT, 'L_LANDAU': L_LANDAU, 'PPC_LANDAU': PPC_LANDAU, 'ALPHA': ALPHA,
              'L_K0': L_K0, 'GRIDS': GRIDS, 'E0_FREE': E0_FREE, 'T_K0': T_K0,
              'zeta_prod': zeta_prod, 'T_PROD': T_PROD, 'Q_LIN_PROD': Q_LIN_PROD, 'K_TH': K_TH,
              'E_DP_STAGE1': E_DP_STAGE1, 'T_STAGE1': T_STAGE1}
    record = {'script': 'validate_espic.py', **stamp(), 'units': UNITS, 'config': config,
              'passed': not failures, 'failures': failures, 'tests': tests}
    return record, failures


# ---- stage 'filters' ------------------------------------------------
def stage_filters():
    """Heating, uniform-mode and Landau errors for each Poisson filter in FILTERS."""
    dx, ppc = GRIDS[0]
    filters = {}
    for name in FILTERS:
        landau = {}
        for mode, (omega_th, gamma_th, t_hi, _) in LANDAU.items():
            run = landau_run(dx, mode, t_hi, poisson_filter=name)
            landau[f'{run["k"]:.2f}'] = {'omega': run['omega'], 'gamma': run['gamma'],
                                         'omega_err': run['omega']/omega_th - 1,
                                         'gamma_err': run['gamma']/gamma_th - 1}
        run = k0_measure(dx, ppc, T_HEAT, seed=SEED_HEAT, poisson_filter=name)
        filters[name] = {'landau': landau,
                         **pick(run, ('heat_rate', 'heat_offset', 'freq_err', 'omega',
                                      'Omega_res', 'gamma', 'ns', 't', 'budget_err'))}
        errs = '  '.join(f'k{k}: w {val["omega_err"]:+.3f} g {val["gamma_err"]:+.2f}'
                         for k, val in landau.items())
        print(f'{name:9s} {errs}  | k0 err {run["freq_err"]:+.1e} damp {run["gamma"]:.1e} | '
              f'heat {run["heat_rate"]:.2e} W_* w_pe '
              f'({run["heat_rate"]*T_PROD/K_TH:.1%} thermal/{T_PROD:.1e}) '
              f'[{run["ns"]:.2f} ns]', flush=True)

    if 'comp_pi3' in filters:                            # the default filter of espic.py
        for entry in filters.values():
            entry['heat_over_default'] = entry['heat_rate']/filters['comp_pi3']['heat_rate']
    config = {'FILTERS': FILTERS, 'dx': dx, 'ppc': ppc, 'L_K0': L_K0,
              'T_HEAT': T_HEAT, 'SEED_HEAT': SEED_HEAT, 'E0_FREE': E0_FREE, 'DT': DT,
              'L_LANDAU': L_LANDAU, 'PPC_LANDAU': PPC_LANDAU, 'ALPHA': ALPHA, 't_fit_min': 50.0,
              'landau_th': {f'{2*np.pi*mode/L_LANDAU:.2f}': {'omega': val[0], 'gamma': val[1]}
                            for mode, val in LANDAU.items()}}
    return {**stamp(), 'config': config, 'filters': filters}


# ---- stage 'grid' ---------------------------------------------------
def stage_grid():
    """Heating, uniform-mode frequency error and damping on the grids of GRID_CHECK."""
    grids = {}
    for dx, ppc in GRID_CHECK:
        run = k0_measure(dx, ppc, T_HEAT, seed=SEED_HEAT)
        grids[f'dx{dx:g}_ppc{ppc}'] = pick(run, ('dx', 'ppc', 'N', 'heat_rate', 'heat_offset',
                                                 'freq_err', 'omega', 'Omega_res', 'gamma',
                                                 'ns', 't', 'budget_err'))
    ref = grids[f'dx{GRID_CHECK[0][0]:g}_ppc{GRID_CHECK[0][1]}']
    for key, entry in grids.items():
        entry['heat_over_ref'] = entry['heat_rate']/ref['heat_rate']
        print(f'grid {key:13s}: heat {entry["heat_rate"]:.2e} W_* w_pe '
              f'({entry["heat_over_ref"]:.1f}x the first), k0 err {entry["freq_err"]:+.1e}, '
              f'damp {entry["gamma"]:.1e}  [{entry["ns"]:.2f} ns]', flush=True)
    config = {'GRID_CHECK': GRID_CHECK, 'poisson_filter': 'comp_pi3', 'L_K0': L_K0,
              'T_HEAT': T_HEAT, 'SEED_HEAT': SEED_HEAT, 'E0_FREE': E0_FREE, 'DT': DT,
              't_fit_min': 50.0}
    return {**stamp(), 'config': config, 'grids': grids}


# ---- stage 'thermostat' ---------------------------------------------
def thermostat_run(cool_every):
    """On-resonance driven run on the first grid of GRIDS with thermostat period cool_every.

    Returns
    -------
    run : dict
        Diagnostic series (K0_KEYS, every DIAG_THERMO steps); 't_s', 'K_th_s', 'Q_cool_s': the
        electron thermal energy [W_*] and the energy removed so far [W_*] sampled after every
        COOL_EVERY-th step, i.e. right after each thermostat application when it is on; and
        the scalars described in the comments below.
    """
    dx, ppc = GRIDS[0]
    pic = ESPIC2D(int(round(L_K0/dx)), L_K0, ppc, E_DP=E_DP_THERMO, dt=DT, seed=SEED_THERMO,
                  cool_every=cool_every)
    K_th_target = pic.K_th_target
    out = {key: [] for key in K0_KEYS}
    t_s, K_th_s, Q_cool_s = [], [], []
    t0 = time.perf_counter()
    for i in range(int(round(T_THERMO/DT))):
        d = pic.step(diag=(i % DIAG_THERMO == 0))
        if d is not None:
            for key in out:
                out[key].append(d[key])
        if pic.step_count % COOL_EVERY == 0:
            t_s.append(pic.t - 0.5*DT)                   # velocities live at half steps
            K_th_s.append(pic.thermal_energy_e())
            Q_cool_s.append(pic.Q_cool)
    wall = time.perf_counter() - t0
    out = {key: np.array(val) for key, val in out.items()}
    K_th_s, Q_cool_s = np.array(K_th_s), np.array(Q_cool_s)

    run = {'cool_every': cool_every, 'K_th_target': K_th_target, **out,
           't_s': np.array(t_s), 'K_th_s': K_th_s, 'Q_cool_s': Q_cool_s,
           # thermal energy at the end, and its extremes over the samples
           'K_th_end_over_target': K_th_s[-1]/K_th_target,
           'K_th_max_over_target': K_th_s.max()/K_th_target,
           'K_th_min_over_target': K_th_s.min()/K_th_target,
           # energy removed per application = excess reached between two applications
           'excess_max_over_target': np.diff(Q_cool_s, prepend=0.0).max()/K_th_target,
           'K_e_start': out['K_e'][0], 'K_e_end': out['K_e'][-1],
           'K_i_start': out['K_i'][0], 'K_i_end': out['K_i'][-1],
           'Q_in_end': out['Q_in'][-1], 'Q_cool_end': out['Q_cool'][-1],
           'budget_err_end': out['budget_err'][-1],
           'budget_err_max': np.abs(out['budget_err']).max(),
           'budget_err_max_over_Q_in': np.abs(out['budget_err']).max()/out['Q_in'][-1],
           'ns': wall/(T_THERMO/DT)/(2*pic.n_part)*1e9}
    del pic
    return run


def stage_thermostat():
    """The driven run with the thermostat ('cool') and without it ('free')."""
    runs = {'cool': thermostat_run(COOL_EVERY), 'free': thermostat_run(0)}
    for key, run in runs.items():
        print(f'thermostat {key} (cool_every = {run["cool_every"]}): K_th/target = '
              f'{run["K_th_end_over_target"]:.6f} at the end, '
              f'{run["K_th_min_over_target"]:.6f}..{run["K_th_max_over_target"]:.6f} over the '
              f'samples, '
              f'max excess removed {run["excess_max_over_target"]:.2e}; '
              f'K_e {run["K_e_start"]:.4f} -> {run["K_e_end"]:.4f}, '
              f'K_i {run["K_i_start"]:.4f} -> {run["K_i_end"]:.4f}; '
              f'Q_in = {run["Q_in_end"]:.4e}, Q_cool = {run["Q_cool_end"]:.4e}, '
              f'max |budget_err| = {run["budget_err_max"]:.2e} '
              f'({run["budget_err_max_over_Q_in"]:.1e} Q_in)  [{run["ns"]:.2f} ns]', flush=True)
    config = {'E_DP': E_DP_THERMO, 'T_THERMO': T_THERMO, 'SEED_THERMO': SEED_THERMO,
              'COOL_EVERY': COOL_EVERY, 'DIAG_THERMO': DIAG_THERMO, 'dx': GRIDS[0][0],
              'ppc': GRIDS[0][1], 'L_K0': L_K0, 'DT': DT, 'poisson_filter': 'comp_pi3'}
    return {**stamp(), 'config': config, 'runs': runs}


# ---- stage 'thinbox' ------------------------------------------------
def stage_thinbox():
    """Quasi-1D box: Landau damping along x, and the V5 driven run with the y-decoupling
    and budget measurements."""
    dx = GRIDS[0][0]

    # --- Landau damping with the particle number of V1 ---
    N = int(round(L_LANDAU/dx))
    ppc_landau = PPC_LANDAU*N//NY_THIN
    landau = {}
    for mode, (omega_th, gamma_th, t_hi, _) in LANDAU.items():
        run = landau_run(dx, mode, t_hi, Ny=NY_THIN, ppc=ppc_landau)
        landau[f'{run["k"]:.2f}'] = {**pick(run, ('omega', 'gamma', 't', 'rho_k', 't_pk',
                                                  'peaks', 'lnA0')),
                                     'omega_err': run['omega']/omega_th - 1,
                                     'gamma_err': run['gamma']/gamma_th - 1}
        print(f'thinbox k = {run["k"]:.2f}: omega = {run["omega"]:.4f} ({omega_th}), '
              f'gamma = {run["gamma"]:.4f} ({gamma_th})', flush=True)

    # --- Driven run on resonance: y-decoupling, Stage I law, budget ---
    t0 = time.perf_counter()
    pic, t, e0, out = run_k0(dx, PPC_THIN, 0.0, E_DP_STAGE1, T_STAGE1, seed=SEED_THERMO,
                             diag_every=1, Ny=NY_THIN)
    wall = time.perf_counter() - t0
    start = ESPIC2D(pic.N, L_K0, PPC_THIN, E_DP=E_DP_STAGE1, dt=DT, seed=SEED_THERMO,
                    Ny=NY_THIN)                          # the same loading, not advanced
    dvy = pic.sp['e']['vy'] - start.sp['e']['vy']
    dvy_mean = float(dvy.mean())                         # kick by the uniform E_0y
    dvy_max = float(cp.abs(dvy - dvy_mean).max())        # anything else is a leak
    Ex, Ey, _ = pic.grid_field()
    Ex_rms = float(cp.sqrt((Ex**2).mean()))
    Ey_max = float(cp.abs(Ey).max())
    Ex_dy_max = float(cp.abs(Ex - Ex.mean(axis=1, keepdims=True)).max())

    n_per = int(round(2*np.pi/DT))
    box = np.ones(n_per)/n_per
    law_avg = np.convolve(E_DP_STAGE1**2*out['t']**2/4, box, mode='valid')
    t_avg = out['t'][n_per//2:n_per//2 + len(law_avg)]
    late = t_avg > T_STAGE1_FIT
    ratio_Q = (np.convolve(out['Q_in'], box, mode='valid')/law_avg)[late]
    budget = np.abs(out['budget_err']).max()/out['Q_in'][-1]
    ns = wall/(T_STAGE1/DT)/(2*pic.n_part)*1e9
    print(f'thinbox driven: v_y change {dvy_mean:+.1e} (uniform) +- {dvy_max:.1e} (max '
          f'deviation), max |E_y| = {Ey_max:.1e}, '
          f'max y-variation of E_x = {Ex_dy_max:.1e} (rms E_x = {Ex_rms:.1e}); '
          f'<Q_in>/<E^2 t^2/4> = {ratio_Q.min():.4f}..{ratio_Q.max():.4f}; '
          f'max |budget_err|/Q_in = {budget:.1e}  [{ns:.2f} ns]', flush=True)

    driven = {'dvy_mean': dvy_mean, 'dvy_max': dvy_max, 'Ey_max': Ey_max,
              'Ex_dy_max': Ex_dy_max, 'Ex_rms': Ex_rms,
              'ratio_Q_min': ratio_Q.min(), 'ratio_Q_max': ratio_Q.max(),
              'budget_err_max_over_Q_in': budget, 'Q_in_end': out['Q_in'][-1],
              'K_e_start': out['K_e'][0], 'K_e_end': out['K_e'][-1], 'ns': ns,
              'N': pic.N, 'Ny': pic.Ny, 'ppc': PPC_THIN}
    del pic, start, dvy
    config = {'NY_THIN': NY_THIN, 'PPC_THIN': PPC_THIN, 'ppc_landau': ppc_landau, 'dx': dx,
              'L_K0': L_K0, 'L_LANDAU': L_LANDAU, 'ALPHA': ALPHA, 'E_DP': E_DP_STAGE1,
              'T': T_STAGE1, 't_fit_min': T_STAGE1_FIT, 'seed': SEED_THERMO, 'DT': DT,
              'poisson_filter': 'comp_pi3',
              'landau_th': {f'{2*np.pi*mode/L_LANDAU:.2f}': {'omega': val[0], 'gamma': val[1]}
                            for mode, val in LANDAU.items()}}
    return {**stamp(), 'config': config, 'landau': landau, 'driven': driven}


# ---- main -----------------------------------------------------------
failures = []
wall_start = time.perf_counter()

if 'tests' in STAGES:
    record, failures = stage_tests()
    record['wall_s'] = time.perf_counter() - wall_start
    write_json(OUT_TESTS, record)
    print(f'Wrote {OUT_TESTS}  ({record["wall_s"]:.0f} s)', flush=True)

NUMERICS = (('filters', stage_filters), ('grid', stage_grid),
            ('thermostat', stage_thermostat), ('thinbox', stage_thinbox))
for stage, stage_func in NUMERICS:
    if stage not in STAGES:
        continue
    wall0 = time.perf_counter()
    try:
        record = stage_func()
    except Exception as exc:  # keep the other stages; reported at the end
        print(f'  [FAIL] stage {stage}: {type(exc).__name__}: {exc}', flush=True)
        failures.append(f'stage {stage} crashed')
        continue
    record['wall_s'] = time.perf_counter() - wall0
    update_numerics(stage, record)
    print(f'Wrote stage {stage} to {OUT_NUMERICS}  ({record["wall_s"]:.0f} s)', flush=True)

print(f'total {time.perf_counter() - wall_start:.0f} s', flush=True)
if failures:
    raise RuntimeError(f'validation failed: {", ".join(failures)}')
print('all checks passed' if 'tests' in STAGES else 'stages finished', flush=True)

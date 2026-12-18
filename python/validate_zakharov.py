"""
Z0 validation of the driven Zakharov solver (zakharov.py).

Workflow:
  V1  Stage I: W0 = E_DP^2 t^2/4 and P_in = E_DP^2 t/2 with no sidebands.
  V2  Plasmon number conserved with drive and damping off (Zakharov invariant).
  V3  Budget identity d(W0 + Ws)/dt = P_in - P_loss with drive, damping and turbulence on;
      the trapezoid quadrature is O(dt^2), so the residual must converge at that order.
  V4  Modulational-instability growth rate of a k = 0 pump against the analytic dispersion
      relation (omega^2 - mu beta^2 k^2)(omega^2 - Omega^2) = (mu/4) k^2 A^2 Omega,
      Omega = (3/2) k^2, in 1D and in 2D with k parallel to the pump.
  V5  2D: a sideband with k perpendicular to the pump stays inert (longitudinal projection).
  MI scan (informational, not pass/fail): the V4 measurement in 1D for the box harmonics
      m_fastest + MI_SCAN_OFFSETS, for a plot of the growth rate against k. It runs on numpy,
      as the 1D production runs do (the GPU is launch-bound in 1D).

Units as in zakharov.py: x [lambda_De], t [1/omega_p], energies [W_*], powers [omega_p W_*],
growth rates [omega_p].

Output:
  pass/fail lines on stdout
  OUT_JSON  per test: name, passed, tolerance, the measured scalars and the series behind
            them; the MI scan with the analytic curve; backend, grid sizes and run times.
Raises RuntimeError if any test fails, after OUT_JSON is written.
"""

import json
import os
import time
from pathlib import Path

import numpy as np

from zakharov import DrivenZakharov, HAVE_CUPY, me_over_mp


# ---- configuration --------------------------------------------------
E_DP_LINEAR = 1e-4            # V1 drive, far below any nonlinearity
E_DP_BUDGET = 1e-3            # V3 drive, strong enough to reach the turbulent state
A2_PUMP = 0.04                # V4/V5 pump energy |E_0|^2 [W_*]
L_MI = 1600.0                 # V4/V5 box [lambda_De]; MI needs k < A/(sqrt(6) beta) ~ 0.04
TOL_STAGE_ONE = 1e-10
TOL_PLASMON = 1e-8
TOL_BUDGET = 1e-4
TOL_MI = 0.03

MI_SCAN_OFFSETS = (-3, -2, -1, 0, 1, 2, 3)   # box harmonics around the fastest; () skips the scan
N_MI_SERIES = 20              # V4: steps between stored sideband amplitudes
N_MI_CURVE = 240              # points of the analytic gamma_MI(k) curve stored with the scan

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE.parent / 'data' / 'validation' / 'zakharov_validation.json'


# ---- helpers --------------------------------------------------------
def report(name, ok, detail):
    print(f'  [{"PASS" if ok else "FAIL"}] {name}: {detail}', flush=True)
    return ok


def backend_of(model):
    """Array backend of a solver, 'cupy' or 'numpy'."""
    return 'cupy' if model.xp is not np else 'numpy'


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


def write_json(summary):
    """Write the validation summary to OUT_JSON through a temporary file."""
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUT_JSON.with_name(OUT_JSON.name + '.tmp')
    with open(tmp, 'w') as f:
        json.dump(jsonable(summary), f, indent=1)
    os.replace(tmp, OUT_JSON)


def gamma_MI(k, A2, mu=me_over_mp, beta2=4.0):
    """Analytic MI growth rate [omega_p] of a k = 0 pump, |E_0|^2 = A2 [W_*], at k [1/lambda_De]."""
    Omega = 1.5*k**2
    omega_s2 = mu*beta2*k**2
    coeffs = [1.0, -(omega_s2 + Omega**2), omega_s2*Omega**2 - 0.25*mu*k**2*A2*Omega]
    omega2s = np.roots(coeffs).astype(complex)
    return max(np.sqrt(omega2).imag for omega2 in omega2s)


def fastest_box_mode(A2, L, m_max=16):
    """Box harmonic m with the largest analytic MI growth rate, and that rate [omega_p]."""
    gammas = {m: gamma_MI(2*np.pi*m/L, A2) for m in range(1, m_max)}
    m_best = max(gammas, key=gammas.get)
    return m_best, gammas[m_best]


def measured_growth(model, idx, t_end, dt, window):
    """Growth rate [omega_p] of the amplitude |E_hat[idx]|, fitted over the last `window`;
    also the times [1/omega_p] and |E_hat[idx]|^2 [W_*] of every step."""
    ts, amp2s = [], []
    for _ in range(int(round(t_end/dt))):
        model.step(dt)
        ts.append(model.t)
        amp2s.append(float(model.xp.abs(model.E_hat[idx])**2))
    ts, amp2s = np.array(ts), np.array(amp2s)
    sel = ts > t_end - window
    return 0.5*np.polyfit(ts[sel], np.log(amp2s[sel]), 1)[0], ts, amp2s


def MI_growth_run(ndim, m, gamma_th, use_gpu=True):
    """Pump |E_0|^2 = A2_PUMP plus the sideband pair +-m along the pump, run for 12 analytic
    e-folds; the rate is fitted over the last 40%.

    Returns
    -------
    run : dict
        'gamma_num' [omega_p], 'k' [1/lambda_De], 't_end' and 't_fit_min' [1/omega_p], the
        sideband series 't', 'amp2' (every N_MI_SERIES steps) and the grid and backend.
    """
    model = DrivenZakharov(ndim, 256, L_MI, 0.0, Gamma_c=0.0, nu_s=0.0, use_gpu=use_gpu)
    model.E_hat[(0,) + (0,)*ndim] = np.sqrt(A2_PUMP)
    idx_p = (0, m) + (0,)*(ndim - 1)
    idx_m = (0, -m) + (0,)*(ndim - 1)
    model.E_hat[idx_p] = 1e-8
    model.E_hat[idx_m] = 1e-8
    t_end = 12/gamma_th
    gamma_num, ts, amp2s = measured_growth(model, idx_p, t_end, 0.5, 0.4*t_end)
    return {'gamma_num': gamma_num, 'm': m, 'k': 2*np.pi*m/L_MI, 't_end': t_end,
            't_fit_min': 0.6*t_end, 't': ts[::N_MI_SERIES], 'amp2': amp2s[::N_MI_SERIES],
            'ndim': ndim, 'N': model.N, 'L': L_MI, 'dt': 0.5, 'backend': backend_of(model)}


# ---- tests ----------------------------------------------------------
def test_stage_one():
    model = DrivenZakharov(1, 64, 64.0, E_DP_LINEAR)
    out = model.run(2000.0, 1.0, diag_every=100)
    ts = out['t']
    W0_law = E_DP_LINEAR**2*ts**2/4
    P_law = E_DP_LINEAR**2*ts/2
    err_W0 = np.max(np.abs(out['W0']/W0_law - 1))
    err_P = np.max(np.abs(out['P_in']/P_law - 1))
    ok = report('V1 Stage I t^2 law', err_W0 < TOL_STAGE_ONE and err_P < TOL_STAGE_ONE,
                f'max rel err W0 = {err_W0:.1e}, P_in = {err_P:.1e}')
    return {'name': 'V1 Stage I t^2 law', 'passed': ok, 'tolerance': TOL_STAGE_ONE,
            'err_W0': err_W0, 'err_P_in': err_P, 'E_DP': E_DP_LINEAR,
            't': ts, 'W0': out['W0'], 'P_in': out['P_in'], 'W0_law': W0_law, 'P_in_law': P_law,
            'ndim': 1, 'N': 64, 'L': 64.0, 'dt': 1.0, 'backend': backend_of(model)}


def test_plasmon_conservation():
    model = DrivenZakharov(2, 64, 256.0, 0.0, Gamma_c=0.0, nu_s=0.0)
    model.E_hat[0, 0, 0] = 0.1
    model.seed_noise(1e-3, k_seed=0.4, seed=1)
    W_start = sum(model.mode_energies()[:2])
    out = model.run(3000.0, 0.5, diag_every=200)
    drift = abs((out['W0'][-1] + out['Ws'][-1])/W_start - 1)
    ok = report('V2 plasmon number', drift < TOL_PLASMON,
                f'relative drift {drift:.1e} over t = 3000 (nu_rms = {out["nu_rms"][-1]:.1e})')
    return {'name': 'V2 plasmon number', 'passed': ok, 'tolerance': TOL_PLASMON,
            'drift': drift, 'W_start': W_start, 'nu_rms_end': out['nu_rms'][-1],
            't': out['t'], 'W_rel': (out['W0'] + out['Ws'])/W_start - 1, 'nu_rms': out['nu_rms'],
            'ndim': 2, 'N': 64, 'L': 256.0, 'dt': 0.5, 'backend': backend_of(model)}


def test_budget():
    rels, runs = [], {}
    for dt in (1.0, 0.5):
        model = DrivenZakharov(2, 128, 256.0, E_DP_BUDGET)
        model.seed_noise(1e-8, seed=2)
        out = model.run(20000.0, dt, diag_every=500)
        rels.append(np.max(np.abs(out['budget_err']))/out['Q_in'][-1])
        runs[f'dt{dt:g}'] = {'dt': dt, 'rel_err': rels[-1], 'Q_in_end': out['Q_in'][-1],
                             'Q_loss_end': out['Q_loss'][-1], 'Ws_max': out['Ws'].max(),
                             **{key: out[key] for key in
                                ('t', 'budget_err', 'Q_in', 'Q_loss', 'W0', 'Ws')}}
    order = np.log2(rels[0]/rels[1])
    ok = report('V3 budget identity', rels[1] < TOL_BUDGET and order > 1.5,
                f'max |budget_err|/Q_in = {rels[0]:.1e} (dt=1), {rels[1]:.1e} (dt=0.5), '
                f'order {order:.1f}; Q_in = {out["Q_in"][-1]:.3e}, '
                f'Q_loss = {out["Q_loss"][-1]:.3e}, max Ws = {out["Ws"].max():.2e}')
    return {'name': 'V3 budget identity', 'passed': ok, 'tolerance': TOL_BUDGET,
            'order_min': 1.5, 'dts': [1.0, 0.5], 'rel_errs': rels, 'order': order,
            'E_DP': E_DP_BUDGET, 'runs': runs,
            'ndim': 2, 'N': 128, 'L': 256.0, 'backend': backend_of(model)}


def test_MI_rate(ndim):
    m, gamma_th = fastest_box_mode(A2_PUMP, L_MI)
    run = MI_growth_run(ndim, m, gamma_th)
    gamma_num = run['gamma_num']
    rel = abs(gamma_num/gamma_th - 1)
    ok = report(f'V4 MI growth rate ({ndim}D)', rel < TOL_MI,
                f'k = {2*np.pi*m/L_MI:.4f}, analytic {gamma_th:.4e}, measured {gamma_num:.4e} '
                f'({100*rel:.1f}%)')
    return {'name': f'V4 MI growth rate ({ndim}D)', 'passed': ok, 'tolerance': TOL_MI,
            'gamma_th': gamma_th, 'rel_err': rel, 'A2': A2_PUMP, **run}


def test_perpendicular():
    m, gamma_par = fastest_box_mode(A2_PUMP, L_MI)
    model = DrivenZakharov(2, 64, L_MI, 0.0, Gamma_c=0.0, nu_s=0.0)
    model.E_hat[0, 0, 0] = np.sqrt(A2_PUMP)
    amp0 = 1e-8
    model.E_hat[1, 0, m] = amp0       # k along y, so the longitudinal field is along y
    model.E_hat[1, 0, -m] = amp0
    model.run(12/gamma_par, 0.5, diag_every=1000)
    growth = float(model.xp.abs(model.E_hat[1, 0, m]))/amp0
    ok = report('V5 perpendicular mode inert', growth < 2.0,
                f'amplitude ratio after 12 parallel e-folds: {growth:.3f}')
    return {'name': 'V5 perpendicular mode inert', 'passed': ok, 'tolerance': 2.0,
            'amp_ratio': growth, 'm': m, 'k': 2*np.pi*m/L_MI, 'gamma_par': gamma_par,
            't_end': 12/gamma_par, 'A2': A2_PUMP,
            'ndim': 2, 'N': 64, 'L': L_MI, 'dt': 0.5, 'backend': backend_of(model)}


# ---- MI scan (informational) -----------------------------------------
def MI_scan():
    """Measured and analytic MI growth rate for the harmonics m_fastest + MI_SCAN_OFFSETS in
    1D (numpy); harmonics outside the unstable band are skipped."""
    m_best, _ = fastest_box_mode(A2_PUMP, L_MI)
    rows = []
    for offset in MI_SCAN_OFFSETS:
        m = m_best + offset
        gamma_th = gamma_MI(2*np.pi*m/L_MI, A2_PUMP) if m >= 1 else 0.0
        if gamma_th <= 0:
            print(f'  MI scan: m = {m} is outside the unstable band, skipped', flush=True)
            continue
        run = MI_growth_run(1, m, gamma_th, use_gpu=False)
        rows.append((m, run['k'], gamma_th, run['gamma_num']))
        print(f'  MI scan: m = {m:2d}, k = {run["k"]:.4f}, analytic {gamma_th:.4e}, '
              f'measured {run["gamma_num"]:.4e} ({100*(run["gamma_num"]/gamma_th - 1):+.2f}%)',
              flush=True)

    if not rows:
        raise ValueError(f'MI scan: no harmonic of {m_best} + {MI_SCAN_OFFSETS} is unstable')
    ms, ks, gamma_ths, gamma_nums = (np.array(col) for col in zip(*rows))

    # Analytic curve from k -> 0 to 20% beyond the largest harmonic of the scan:
    k_max = 1.2*2*np.pi*(m_best + max(MI_SCAN_OFFSETS))/L_MI
    k_curve = np.linspace(0.0, k_max, N_MI_CURVE + 1)[1:]
    gamma_curve = np.array([gamma_MI(k, A2_PUMP) for k in k_curve])
    return {'ms': ms.astype(int), 'ks': ks, 'gamma_th': gamma_ths, 'gamma_num': gamma_nums,
            'rel_err': gamma_nums/gamma_ths - 1, 'k_curve': k_curve, 'gamma_curve': gamma_curve,
            'A2': A2_PUMP, 'ndim': 1, 'N': 256, 'L': L_MI, 'dt': 0.5, 'backend': 'numpy'}


# ---- main -----------------------------------------------------------
print('Z0 validation of zakharov.py', flush=True)
TESTS = (('V1', test_stage_one, ()), ('V2', test_plasmon_conservation, ()),
         ('V3', test_budget, ()), ('V4_1D', test_MI_rate, (1,)), ('V4_2D', test_MI_rate, (2,)),
         ('V5', test_perpendicular, ()))
wall_start = time.time()
records = {}
for key, test, args in TESTS:
    wall0 = time.time()
    records[key] = test(*args)
    records[key]['wall_s'] = time.time() - wall0

results = [record['passed'] for record in records.values()]
n_fail = len(results) - sum(results)
print(f'{sum(results)}/{len(results)} passed', flush=True)

summary = {'script': 'validate_zakharov.py', 'date': time.strftime('%Y-%m-%d %H:%M:%S'),
           'job_id': os.environ.get('SLURM_JOB_ID', ''),
           'backend': 'cupy' if HAVE_CUPY else 'numpy',
           'units': 'x [lambda_De], t [1/omega_p], energies [W_*], powers [omega_p W_*], '
                    'growth rates [omega_p]',
           'n_tests': len(results), 'n_passed': sum(results),
           'wall_s': time.time() - wall_start, 'tests': records}
write_json(summary)

if MI_SCAN_OFFSETS:
    wall0 = time.time()
    summary['MI_scan'] = MI_scan()
    summary['MI_scan']['wall_s'] = time.time() - wall0
    summary['wall_s'] = time.time() - wall_start
    write_json(summary)
print(f'Wrote {OUT_JSON}  ({summary["wall_s"]:.0f} s)', flush=True)

if n_fail:
    raise RuntimeError(f'{n_fail} validation test(s) failed')

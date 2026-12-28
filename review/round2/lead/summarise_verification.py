"""
Tables of the verification runs of review/REVIEW_2.md (2026-12-26).

Reads the extended 1D sweeps (ext1d/, run_1d_extended.py) and the GPU runs (gpu/,
run_gpu_case.py) and prints, for each group, the deposited fraction f = Q_in/Q_lin at the
end of the production window and at the end of the run:

  1. 1D sweeps continued to Delta = +1.2e-2 omega_p (finding H2).
  2. 2D sweeps continued from the production checkpoints (H2).
  3. Reversed 2D sweeps at three rates (M3).
  4. Heated sweeps with the relativistic shift against the quasi-static model (H1, M4).

Units: detuning Delta [omega_p], energies [W_* = n0 T_e/2], times [1/omega_p].
Runs that are not finished yet are reported as missing.
"""
import sys
from pathlib import Path

import numpy as np

REPO = Path('/global/u1/g/gab97/entity/dark_photon_nl_plasma')
sys.path.insert(0, str(REPO / 'python'))
import analysis as an                      # noqa: E402
import prerecomb_estimates as pe           # noqa: E402

HERE = Path(__file__).resolve().parent
TABLES = REPO / 'data' / 'tables'
X_PROD_1D = 4e-3               # production end of the 1D and Z2d sweeps after the crossing
X_PROD_ZP = 2e-3               # production end of the Zp-grid sweeps (Zrev-2D)
ZETA_REF_1E4 = 6.3e-4          # 2D linewidth at E_DP = 1e-4 [omega_p]
ZETA_ZH = 1.264e-3             # 2D linewidth at E_DP = 3e-4 [omega_p]
WS_IGNITED = 1e-3              # sideband energy that marks ignition [W_*]
HEAT_REF = ('Zheat-ref', 'Zheat-ref-s1')       # unheated references of the heated runs
SIGMA_Z1E5 = 2.786             # shift per unit heating at the corrected z = 1e5 solution


def at_detuning(run, x_after, rate, t_cross, key):
    """Value of run[key] when the sweep has moved x_after past the crossing."""
    i = int(np.argmin(np.abs(rate*(run['t'] - t_cross) - x_after)))
    return float(run[key][i])


def first_check_run():
    """The seed-0 run of check_1d_window.py (2026-12-25), with the settings it was run at."""
    out = dict(np.load(HERE / 'check_1d_window_seed0.npz'))
    out.update(wdot=1e-8, dt=1.0, seed=0, N=512, L=1024.0, t_cross=4e5,
               Q_lin=np.pi*1e-8/2e-8, finished=True)
    return out


def table_1d():
    """Extended 1D sweeps: f at the production end and at the end of the run."""
    print('1. 1D sweeps continued to |Delta| = 1.2e-2 after the crossing (E_DP = 1e-4); '
          'columns at |Delta| = 4e-3 (production end), 8e-3 and the end')
    print('   wdot      dt  seed     L   f(4e-3)   stored   f(8e-3)   f(end)  loss(end)  '
          'budget')
    runs = [first_check_run()]
    runs += [np.load(path) for path in sorted((HERE / 'ext1d').glob('ext1d_*.npz'))]
    for run in runs:
        if not bool(run['finished']):
            print(f'   wdot = {float(run["wdot"]):+.0e}: not finished')
            continue
        wdot, rate = float(run['wdot']), abs(float(run['wdot']))
        t_cross, Q_lin = float(run['t_cross']), float(run['Q_lin'])
        name = (f'zak1d_Edp1e-04_N{int(run["N"])}_L{float(run["L"]):.0f}_nus0.5_wdot{wdot:.0e}'
                f'_seed{int(run["seed"])}_v0.npz')
        stored = '   -  '
        if (TABLES / name).exists():
            stored = f'{np.load(TABLES / name)["Q_in"][-1]/Q_lin:.4f}'
        f_prod = at_detuning(run, X_PROD_1D, rate, t_cross, 'Q_in')/Q_lin
        f_mid = at_detuning(run, 8e-3, rate, t_cross, 'Q_in')/Q_lin
        print(f'   {wdot:+.0e}  {float(run["dt"]):.0f}   {int(run["seed"])}   '
              f'{float(run["L"]):5.0f}   {f_prod:.4f}   {stored}    {f_mid:.4f}   '
              f'{run["Q_in"][-1]/Q_lin:.4f}   {run["Q_loss"][-1]/Q_lin:.4f}   '
              f'{run["budget_err"][-1]/run["Q_in"][-1]:+.0e}')


def table_2d():
    """Continued and reversed 2D sweeps."""
    print('\n2. 2D sweeps continued from the production checkpoints')
    for case, x_prod in (('cont-Z2d-w1e-8', X_PROD_1D), ('cont-Zrev-2D', X_PROD_ZP)):
        path = HERE / 'gpu' / f'{case}.npz'
        if not path.exists():
            print(f'   {case}: missing')
            continue
        run = np.load(path)
        Q_lin, rate = float(run['par_Q_lin']), abs(float(run['par_wdot']))
        x_end = rate*(run['t'][-1] - float(run['par_t_cross']))
        Q_in = run['Q_in']
        print(f'   {case}: f = {Q_in[0]/Q_lin:.4f} at |Delta| = {x_prod:.0e} (production end), '
              f'{Q_in[-1]/Q_lin:.4f} at {x_end:.1e}; range over the continuation '
              f'{Q_in.min()/Q_lin:.4f} to {Q_in.max()/Q_lin:.4f}')

    print('\n3. Reversed 2D sweeps (N = 256, L = 512, start at Delta = +2e-3)')
    print('   wdot      A     ignition [zeta]   f(-2e-3)   f(end)   end Delta')
    stored = np.load(TABLES / 'zak2d_Edp1e-04_N256_L512_nus0.5_wdot-1e-08_seed0_v0.npz')
    rows = [('Zrev-2D (stored)', -1e-8, 2e-3/1e-8, stored)]
    for case in ('rev-w3e-9', 'rev-w1e-9'):
        path = HERE / 'gpu' / f'{case}.npz'
        if path.exists():
            run = np.load(path)
            rows.append((case, float(run['par_wdot']), float(run['par_t_cross']), run))
        else:
            print(f'   {case}: missing')
    for case, wdot, t_cross, run in rows:
        rate = abs(wdot)
        Q_lin = np.pi*1e-8/(2*rate)
        delta = wdot*(run['t'] - t_cross)
        ignited = np.flatnonzero(run['Ws'] > WS_IGNITED)
        x_ign = delta[ignited[0]]/ZETA_REF_1E4 if ignited.size else np.nan
        f_prod = at_detuning(run, X_PROD_ZP, rate, t_cross, 'Q_in')/Q_lin
        print(f'   {wdot:+.0e}  {ZETA_REF_1E4/np.sqrt(rate):4.1f}      {x_ign:+.2f}         '
              f'{f_prod:.4f}    {run["Q_in"][-1]/Q_lin:.4f}   {delta[-1]:+.1e}   {case}')


def table_heated():
    """Heated sweeps with the shift against quasi_static_deposit at the measured heating."""
    print('\n4. Heated sweeps with the relativistic shift (E_DP = 3e-4, wdot = 1e-8)')
    f_ref = np.mean([an.deposit_fraction(label) for label in HEAT_REF])
    f0 = an.quasi_static_deposit(0.0, window=pe.WINDOW)['f']
    t_window = pe.WINDOW*ZETA_ZH/1e-8                       # deposit window [1/omega_p]
    print(f'   unheated reference f_ref = {f_ref:.4f} (two seeds); model f(0, 0) = {f0:.4f}')

    runs = {}
    for case in ('heat-twin', 'heat-z1e5', 'heat-coded', 'heat-R25'):
        path = HERE / 'gpu' / f'{case}.npz'
        if path.exists():
            runs[case] = np.load(path)
        else:
            print(f'   {case}: missing')

    # Mean heating without shift: measured in the twin; D C / f is the same for every C.
    D_of = {'heat-coded': 0.501, 'heat-R25': 7.289}         # design values (run_gpu_case.py)
    if 'heat-twin' in runs:
        twin = runs['heat-twin']
        C, nu_r = float(twin['par_heat_capacity']), float(twin['par_relax_rate'])
        D_twin = twin['Q_cool'][-1]/(C*nu_r*t_window)
        f_twin = twin['Q_in'][-1]/float(twin['par_Q_lin'])
        model = an.quasi_static_deposit(D_twin, 0.0, window=pe.WINDOW)['f']/f0
        print(f'   heat-twin: f = {f_twin:.4f}, f/f_ref = {f_twin/f_ref:.3f}, measured D = '
              f'{D_twin:.3f}, theta_max = {twin["theta"].max():.2f}; model f/f(0) = {model:.3f}')
        D_of['heat-z1e5'] = D_twin

    print('   case         D      sigma   sigma D   f       f/f_ref   model    model/run')
    for case in ('heat-z1e5', 'heat-coded', 'heat-R25'):
        if case not in runs or case not in D_of:
            continue
        run = runs[case]
        D = D_of[case]
        sigma = float(run['par_rel_shift'])/ZETA_ZH
        f_run = run['Q_in'][-1]/float(run['par_Q_lin'])
        model = an.quasi_static_deposit(D, sigma, window=pe.WINDOW)['f']/f0
        print(f'   {case:11s}  {D:5.3f}  {sigma:6.3f}  {sigma*D:6.2f}   {f_run:.4f}  '
              f'{f_run/f_ref:.3f}     {model:.3f}    {model/(f_run/f_ref):.2f}')

    if 'heat-z1e5' in runs:
        _, _, _, f_inf = an._qs_profile()
        ratio = runs['heat-z1e5']['Q_in'][-1]/float(runs['heat-z1e5']['par_Q_lin'])/f_ref
        print(f'   weakening at z = 1e5 implied by the run at the corrected point: '
              f'(f_inf f/f_ref)^-1/2 = {(f_inf*ratio)**-0.5:.2f} (corrected solve 2.16, as '
              f'coded 1.69; sigma = {SIGMA_Z1E5})')


def main():
    table_1d()
    table_2d()
    table_heated()


if __name__ == '__main__':
    main()

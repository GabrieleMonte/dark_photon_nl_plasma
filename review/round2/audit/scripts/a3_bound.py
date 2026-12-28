"""Finding 1: independent inputs at z = 2-6, heat capacities, equilibration, and the bound."""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

RC = Path('/tmp/claude-115361/s/359166081400/scratchpad/audit/rc')
E_SCAN, ZR = 1e-4, 6.9e-4

# ---- constants (own values) ---------------------------------------------------
h = 0.674
H0 = 100*h/3.0856775814e19          # [1/s]
Om_m, Om_r = 0.315, 9.2e-5
nb0 = 2.503e-7                      # [cm^-3]
rho_c_h2 = 1.0537e4                 # [eV cm^-3]
Om_c_h2 = 0.120
rho_g0 = 0.2606                     # [eV cm^-3]
me_c2 = 510998.95                   # [eV]
sigT, c = 6.6524587e-25, 2.99792458e10
m_e, m_p = 9.1093837e-28, 1.67262192e-24     # [g]
Yp = 0.245
ZETA_1E4, P_EXP = 6.3e-4, 0.70
T0 = 0.86                           # [eV], 1e4 K
BUDGET = 1.0                        # [eV per baryon]

# ---- scan profile --------------------------------------------------------------
d = np.load(RC/'data'/'detune'/'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz',
            allow_pickle=True)
res = dict(d['results'].item())
hx = np.array(sorted(x for b, x in res if b == 'hot'), dtype=float)
hg = np.array([2*ZR*res[('hot', x)]['P']/E_SCAN**2 for x in hx])
hge = np.array([2*ZR*res[('hot', x)]['P_err']/E_SCAN**2 for x in hx])


def profile(g=hg, x_on=-0.58, x_max=2.0, clip=True, n=40001, x_end=None, tail=None):
    xe = hx[-1] if x_end is None else x_end
    xs = np.linspace(hx[0], xe, n)
    gs = np.interp(xs, hx, np.clip(g, 0, None) if clip else g, right=0.0)
    gs[xs < x_on] = 0
    if x_max is not None:
        gs[xs > x_max] = 0
    if tail is not None:
        gs = np.where(xs > tail[0], tail[1](xs), gs)
    return xs, gs


def fR(R, xs, gs):
    return np.trapezoid(gs/(1 + R*gs/np.pi), xs)/np.pi


def bound(R_lin, prof, p=P_EXP):
    fun = lambda ls: np.log10(fR(R_lin*10**(ls*(2 - p)), *prof)) + 2*ls
    return 10**brentq(fun, 0.0, 4.0)


core, wing = profile(), profile(x_max=None)

# ---- inputs --------------------------------------------------------------------
n_H, n_He = (1 - Yp), Yp/4            # per baryon
print('particles per baryon: nuclei', n_H + n_He, ' e (He+)', n_H + n_He, ' e (He++)',
      n_H + 2*n_He)
print(f'{"z":>3s}{"m":>10s}{"eps_lin":>10s}{"E_DP":>10s}{"zeta":>10s}{"wdot":>10s}{"A":>7s}'
      f'{"t_cr[s]":>9s}{"t_cr H":>9s}{"tC H":>6s}{"t_ei[s]":>9s}{"t_ei/t_cr":>10s}'
      f'{"t_ee/t_cr":>10s}{"R_rev":>6s}{"R_e+i":>6s}{"R_e":>6s}')
Rs = {}
for z in (2.0, 4.0, 6.0):
    x_e = 0.82                                           # the review's choice
    n_b = nb0*(1 + z)**3
    n_e = x_e*n_b
    n_i = (n_H + n_He)*n_b
    H = H0*np.sqrt(Om_r*(1 + z)**4 + Om_m*(1 + z)**3 + 1 - Om_m)
    w_p = 5.64e4*np.sqrt(n_e)
    rho_DM = Om_c_h2*rho_c_h2*(1 + z)**3
    wdot = 1.5*H/w_p
    # Q_lin [energy density] = P_LZ rho_DM = pi eps^2 w_p/(3H) rho_DM = BUDGET n_b
    eps_lin = np.sqrt(BUDGET*n_b*3*H/(np.pi*rho_DM*w_p))
    E_DP = eps_lin*np.sqrt(2*rho_DM/(n_e*T0))
    # cross-check through Q_lin = pi E^2/(2 wdot) W_*, W_* = n_e T/2
    Q_chk = np.pi*E_DP**2/(2*wdot)*n_e*T0/2/n_b
    assert abs(Q_chk/BUDGET - 1) < 1e-10, Q_chk
    zeta = ZETA_1E4*(E_DP/1e-4)**P_EXP
    span = 2.16
    t_cr = span*zeta/(wdot*w_p)
    nuC = 4*sigT*c*rho_g0*(1 + z)**4/(3*me_c2)
    t_C = (1 + x_e)/x_e/(2*nuC)
    # e-i temperature equilibration (NRL): nu = 1.8e-19 sqrt(m_e m_i) n_i lnL/(m_i T_e)^1.5
    lnL = 23 - np.log(np.sqrt(n_e)*T0**-1.5)
    nu_eq = 1.8e-19*np.sqrt(m_e*m_p)*n_i*lnL/(m_p*T0 + m_e*T0)**1.5
    nu_ee = 2.91e-6*n_e*lnL*T0**-1.5
    dT_rev = BUDGET/(1.5*(1 + x_e))
    dT_ei = BUDGET/(1.5*(x_e + n_H + n_He))
    dT_e = BUDGET/(1.5*x_e)
    R_rev, R_ei, R_e = (1.25*dT/me_c2/zeta for dT in (dT_rev, dT_ei, dT_e))
    Rs[z] = (R_rev, R_ei, R_e, eps_lin)
    print(f'{z:3.0f}{w_p*6.582e-16:10.2e}{eps_lin:10.2e}{E_DP:10.2e}{zeta:10.2e}{wdot:10.2e}'
          f'{zeta/np.sqrt(wdot):7.0f}{t_cr:9.1e}{t_cr*H:9.1e}{t_C*H:6.1f}{1/nu_eq:9.1e}'
          f'{1/nu_eq/t_cr:10.0f}{1/nu_ee/t_cr:10.2f}{R_rev:6.1f}{R_ei:6.1f}{R_e:6.1f}')
print('lnLambda', lnL, ' dT/T at budget: review', dT_rev/T0, ' e+i', dT_ei/T0, ' e only',
      dT_e/T0)

# ---- the bound -----------------------------------------------------------------
R_rev, R_ei, R_e, eps_lin = Rs[2.0]
print('\n--- bound / eps_lin at z = 2 ---')
print(f'{"capacity":>10s}{"R_lin":>6s}{"p":>6s}{"core":>7s}{"wing":>7s}{"R_b core":>9s}'
      f'{"R_b wing":>9s}{"f core":>8s}{"f wing":>8s}')
for name, Rl in (('review', R_rev), ('e+ions', R_ei), ('e only', R_e)):
    for p in (0.571, 0.645, 0.70, 0.75):
        # exponent varied about the weakest simulated drive (E_DP = 1e-6), not about 1e-4
        Rl_p = Rl*(3.67e-10/1e-6)**(0.70 - p)
        sc, sw = bound(Rl_p, core, p), bound(Rl_p, wing, p)
        print(f'{name:>10s}{Rl_p:6.1f}{p:6.3f}{sc:7.2f}{sw:7.2f}{Rl_p*sc**(2-p):9.0f}'
              f'{Rl_p*sw**(2-p):9.0f}{sc**-2:8.4f}{sw**-2:8.4f}')

# ---- sensitivity to the far wing ------------------------------------------------
print('\n--- sensitivity of the bound to the unmeasured far wing (R_lin = review 9.1, p = 0.70)')
print('hot-branch g and error beyond x = 1:',
      [(float(x), round(float(g), 3), round(float(e), 3)) for x, g, e in zip(hx, hg, hge)
       if x > 1])
for label, prof in (
        ('core x<=2 (review)', core),
        ('clipped noise to x=8 (review "wing")', wing),
        ('core x<=1.5', profile(x_max=1.5)),
        ('core + flat g=0.01 for 2<x<8', profile(tail=(2.0, lambda x: 0.01 + 0*x))),
        ('core + flat g=0.03 for 2<x<8', profile(tail=(2.0, lambda x: 0.03 + 0*x))),
        ('core + flat g=0.03 for 2<x<20', profile(x_end=20, tail=(2.0, lambda x: 0.03+0*x))),
        ('core + Lorentz tail 0.084(1.5/x)^2 to x=50',
         profile(x_end=50, n=200001, tail=(2.0, lambda x: 0.084*(1.5/x)**2))),
        ('core + linear-oscillator tail 1/x^2*? g=0.1/x^2 to 50',
         profile(x_end=50, n=200001, tail=(2.0, lambda x: 0.1/x**2)))):
    f0 = fR(0, *prof)
    vals = [fR(R, *prof)/f0 for R in (9, 30, 100)]
    sb = bound(R_rev, prof)
    sbe = bound(R_e, prof)
    print(f'{label:48s} f0 = {f0:.3f}  f/f0 at R = 9, 30, 100: '
          + ', '.join(f'{v:.3f}' for v in vals) + f'  bound {sb:5.2f} (R={R_rev*sb**1.3:4.0f})'
          f'  e-only bound {sbe:5.2f}')

# ---- Monte Carlo over the block errors of the scan points ------------------------
rng = np.random.default_rng(1)
bc, bw = [], []
for i in range(400):
    g = hg + hge*rng.normal(size=hg.size)
    bc.append(bound(R_rev, profile(g=g)))
    bw.append(bound(R_rev, profile(g=g, x_max=None)))
bc, bw = np.array(bc), np.array(bw)
print(f'\nMC over scan block errors (400 draws, R_lin = {R_rev:.1f}): core bound '
      f'{np.percentile(bc, [2.5, 16, 50, 84, 97.5]).round(2)}, wing bound '
      f'{np.percentile(bw, [2.5, 16, 50, 84, 97.5]).round(2)}')

# asymptotic check: f -> span/R => (eps/eps_lin)^p = R_lin/(pi f0-normalised span)
for R in (30, 100, 300, 1000):
    print(f'R = {R}: core f = {fR(R, *core):.4f}, R f = {R*fR(R, *core):.3f}; wing f = '
          f'{fR(R, *wing):.4f}, R f = {R*fR(R, *wing):.3f}')

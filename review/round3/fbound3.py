"""Delta-form f with vectorised bisection (monotone closures) + slow-sweep ODE (any closure)."""
import numpy as np
from scipy.integrate import solve_ivp
import sys
sys.path.insert(0, '/tmp/claude-115361/s/486458484722/scratchpad/check_agent')

def W_of_Delta(D, E, gam, it=200):
    lo = np.full_like(D, -120.0); hi = np.full_like(D, 60.0)
    for _ in range(it):
        mid = 0.5*(lo+hi); W = np.exp(mid)
        h = 4*W*(gam(W)**2 + D**2) - E**2
        lo = np.where(h < 0, mid, lo); hi = np.where(h >= 0, mid, hi)
    return np.exp(0.5*(lo+hi))

def f_delta(E, gam):
    W0 = W_of_Delta(np.array([0.0]), E, gam)[0]; g0 = gam(W0)
    D = np.concatenate([np.linspace(0, 50*g0, 2000001)])
    W = W_of_Delta(D, E, gam); g = gam(W)
    integ = g/(g**2 + D**2)
    f = 2/np.pi*np.trapezoid(integ, D) + 2/np.pi*g[-1]/D[-1]
    return f

def f_ode(E, gam, A, span=40.0):
    W0 = W_of_Delta(np.array([0.0]), E, gam)[0]; g0 = gam(W0)
    alpha = (g0/A)**2; D0 = -span*g0; T = 2*span*g0/alpha
    def rhs(t, y):
        Ec = y[0] + 1j*y[1]; W = Ec.real**2 + Ec.imag**2; D = D0 + alpha*t
        d = (-gam(W) + 1j*D)*Ec - 0.5j*E
        return [d.real, d.imag, -E*Ec.imag]
    sol = solve_ivp(rhs, (0, T), [0.0, 0.0, 0.0], rtol=1e-8, atol=1e-13, method='LSODA')
    Qlin = np.pi*E**2/(2*alpha)
    return sol.y[2, -1]/Qlin + 2*(1/np.pi)*(g0/(span*g0))*0  # tails ~1/span small

closures = {
 'q=0.5': lambda W: W**0.5,
 'q=1.218 (p=.709)': lambda W: W**1.218,
 'q=4': lambda W: W**4,
 'floor0.05+W^1.5': lambda W: 0.05 + W**1.5,
 'saturating 2W/(1+W)': lambda W: 2*W/(1+W),
 'exp 1e-3 e^{W/0.05}': lambda W: 1e-3*np.exp(np.minimum(W/0.05, 700)),
 'tanh step w=1e-2 at .1': lambda W: 5*0.5*(1+np.tanh((W-0.1)/1e-2)),
 'tanh step w=1e-4 at .1': lambda W: 5*0.5*(1+np.tanh((W-0.1)/1e-4)),
}
if __name__ == '__main__':
    for E in (0.3, 1.0, 3.0):
        print(f'--- E = {E}')
        for name, gam in closures.items():
            print(f'{name:26s} f_Delta = {f_delta(E, gam):.4f}')

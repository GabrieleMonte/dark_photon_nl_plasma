"""Frozen-temperature linear ion RK4 stability diagnostic, derived from the solver RHS."""
import cmath,math
import numpy as np

def rk4(z):return 1+z+z*z/2+z**3/6+z**4/24

def radius(nu_s):
    roots=(-nu_s+cmath.sqrt(nu_s*nu_s-1),-nu_s-cmath.sqrt(nu_s*nu_s-1))
    def stable(r):return max(abs(rk4(r*x)) for x in roots)<=1
    lo,hi=1e-5,1.
    while stable(hi):hi*=2
    for _ in range(70):
        mid=(lo+hi)/2
        if stable(mid):lo=mid
        else:hi=mid
    return lo

def theta_limit(model,dt):
    # Only the initially supported / dealiased forced ion band is nonzero.
    k2max=float((model.k2*model.mask).max())
    return radius(model.nu_s)**2/(dt*dt*model.mu*model.beta2*k2max)

def ensure_stable_temperature(model,limit,margin=.8):
    theta=max(model.theta,model._theta_ops)
    if not math.isfinite(theta) or theta>=margin*limit:
        raise FloatingPointError(f'Ion RK4 stability guard: theta={theta:.9g}, t={model.t:.9g}, theta_limit={limit:.9g}, margin={margin}; retain last complete checkpoint and refine timestep')

def mode_check(model,theta,dt,steps=12):
    """Apply the actual solver to a single conjugate ion mode, with zero electric field."""
    assert not model._heats and model.E_DP==0 and model.ndim==2
    model._set_theta(theta)
    # Find the actual retained diagonal Fourier index; avoid rounding at the mask edge.
    diagonal=model._to_host(model.mask.diagonal())
    j=int(np.flatnonzero(diagonal[1:model.N//2])[-1]+1)
    pos=(j,j);neg=((-j)%model.N,(-j)%model.N)
    omega=math.sqrt(float(model.ion_k2[pos]))
    lam=omega*(-model.nu_s+cmath.sqrt(model.nu_s**2-1))
    amp=1e-8
    model.nu_hat[pos]=amp;model.nu_hat[neg]=amp
    model.u_hat[pos]=lam*amp;model.u_hat[neg]=lam.conjugate()*amp
    expected=amp*rk4(dt*lam)**steps
    for _ in range(steps):model.step(dt)
    measured=complex(model.nu_hat[pos])
    err=abs(measured-expected)/max(abs(expected),1e-30)
    assert err<1e-10,err
    return {'theta':theta,'dt':dt,'steps':steps,'retained_mode_index':j,
        'theta_limit':theta_limit(model,dt),'one_step_amplification':abs(rk4(dt*lam)),
        'measured_amplitude_ratio':abs(measured)/amp,'expected_amplitude_ratio':abs(expected)/amp,
        'relative_error':err}

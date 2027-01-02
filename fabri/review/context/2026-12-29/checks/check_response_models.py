"""Targeted analysis stress tests of the new heating-to-bound implementation.

No production files are edited. Profile alterations below are explicit sensitivity
experiments, not proposed replacement fits or new observational constraints.
"""
from pathlib import Path
import json, sys
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

ROOT=Path(__file__).resolve().parents[1];SRC=ROOT/'snapshot';OUT=ROOT/'evidence'
sys.path.insert(0,str(SRC/'python'))
import analysis as an
import prerecomb_estimates as pe

def save(name,obj):
    (OUT/name).write_text(json.dumps(obj,indent=2,default=lambda x:x.tolist()))

grid=(2001,3001,1e6)
f_inf=an.adiabatic_f_infinity()['f'];a=an._qs_profile()[2]
rows=[]
for z in (1e6,3e5,1e5,3e4,1e4):
    c=pe.compton_table(f=f_inf,zs=[z]);D0=float(c['dT_over_T'][0]);zr=float(c['zeta_nl'][0]);th=pe.background(z)[1]/pe.me_c2
    r=an.self_detuned_factor(D0,zr,th,window=pe.WINDOW,f_inf=f_inf,grid=grid)
    F=r['F'];s=F*np.sqrt(f_inf);D=D0*s**(2-2*a);sigma=1.25*th/zr*s**(-2*a)
    f0=an.quasi_static_deposit(0,window=pe.WINDOW,grid=grid)['f']
    f=an.quasi_static_deposit(D,sigma,window=pe.WINDOW,grid=grid)['f']
    rows.append(dict(z=z,D0=D0,zeta0=zr,theta0=th,solution=r,
        recomputed_budget_ratio=f_inf*f/f0*F**2,
        D_consistency=D/r['D'],wrong_old_D=D0*s**(-2*a),
        code_heating_over_old_formula=D/(D0*s**(-2*a))))
    save('bound_root_checks.json',rows)
    print('Root',z,r['F'],r['F_lower'],r['in_tested_range'],rows[-1]['recomputed_budget_ratio'],flush=True)

# The same F is applied to published curves with different linear budgets in notebook 09.
# Re-anchor the calculation at each actual curve at two masses in/near the calibrated region.
curves={key:np.loadtxt(SRC/'data/literature'/name) for key,name in (
    ('MW','Cosmology_Witte_homogeneous.txt'),('Arias','Cosmology_Arias.txt'))}
anchors=[]
for z in (1e5,3e4):
    c=pe.compton_table(f=f_inf,zs=[z]);tab=pe.swept_table(f=f_inf,zs=[z]);m=float(tab['m'][0]);eps=float(tab['eps_f1'][0])
    base=next(r for r in rows if r['z']==z)['solution']['F']
    for key,curve in curves.items():
        curve=curve[np.argsort(curve[:,0])]
        el=10**np.interp(np.log10(m),np.log10(curve[:,0]),np.log10(curve[:,1]));k=el/eps
        # At fixed background, a different linear budget raises the reference drive by k,
        # linewidth by k^p, and unshifted heating by k^(2-p).
        sc=an.self_detuned_factor(float(c['dT_over_T'][0])*k**(2-2*a),
            float(c['zeta_nl'][0])*k**(2*a),pe.background(z)[1]/pe.me_c2,
            window=pe.WINDOW,f_inf=f_inf,grid=grid)
        anchors.append(dict(z=z,m=m,curve=key,linear_eps_ratio=k,F_using_generic_budget=base,
            F_reanchored=sc['F'],relative_F_change=sc['F']/base-1,in_tested_range=sc['in_tested_range']))
        print('Anchor',anchors[-1],flush=True)
save('bound_anchor_sensitivity.json',anchors)

# Test the monotonic premise used to label clipped inputs a lower limit. Sampling is
# deliberately limited: even a pass is not a theorem or a validation of a rectangle.
Ds=np.array([.1,.5,1.13,3.,7.3,20.,100.]);Rs=np.array([0.,.5,1.7,3.1,10.,25.,50.,100.])
mono=[]
for D in Ds:
    vals=[]
    for R in Rs:
        vals.append(an.quasi_static_deposit(float(D),float(R/D),window=pe.WINDOW,grid=(1601,2401,1e6))['f'])
    mono.append(vals)
v=np.array(mono)
save('clipping_monotonicity.json',dict(D=Ds,shift=Rs,f=v,
    increasing_with_D=[dict(D_lo=float(Ds[i]),D_hi=float(Ds[i+1]),shift=float(Rs[j]),
        f_lo=float(v[i,j]),f_hi=float(v[i+1,j])) for i,j in zip(*np.where(np.diff(v,axis=0)>1e-4))],
    increasing_with_shift=[dict(D=float(Ds[i]),shift_lo=float(Rs[j]),shift_hi=float(Rs[j+1]),
        f_lo=float(v[i,j]),f_hi=float(v[i,j+1])) for i,j in zip(*np.where(np.diff(v,axis=1)>1e-4))]))
print('Monotonicity violations D/shift',int((np.diff(v,axis=0)>1e-4).sum()),int((np.diff(v,axis=1)>1e-4).sum()),flush=True)

# Hold-derived profile versus the old cold/hot profile still used in the heated model.
original=an._qs_profile; us,gs,a,old_f=original();hold=an.adiabatic_f_infinity()
hx=np.r_[us[0],hold['x'][0]-1e-9,hold['x']];hp=np.r_[0.,0.,np.clip(hold['P'],0,None)]
hg=hp*2*an.ZETA_REF_2D/1e-8
hf=float(np.trapezoid(hg,hx)/np.pi)
variants={'original':(us,gs,a,old_f),
    'zero_noisy_wings':(us,np.where((us>=-.5)&(us<=1.5),gs,0),a,old_f),
    'hold_profile':(hx,hg,a,hf)}
sens=[]
try:
    for name,profile in variants.items():
        an._qs_profile=lambda profile=profile:profile
        f0=an.quasi_static_deposit(0,window=pe.WINDOW,grid=grid)['f']
        for D,R in ((.50,1.7),(1.13,3.1),(7.3,25.),(7.3,48.)):
            f=an.quasi_static_deposit(D,R/D,window=pe.WINDOW,grid=grid)['f']
            sens.append(dict(profile=name,D=D,shift=R,R_deposit=f/f0,f0=f0))
finally:an._qs_profile=original
save('profile_sensitivity.json',sens)
print('Profile sensitivities complete',flush=True)

# Independent accumulated-heat ODE at z=4: compare the notebook's closed-form,
# fixed-temperature profile with the same phenomenological law including theta evolution.
scan=an.detune_profile(2);xs=np.linspace(scan['hot']['x'][0],scan['hot']['x'][-1],4001)
g=np.interp(xs,scan['hot']['x'],np.clip(scan['hot']['P'],0,None))*2*scan['zeta_ref']/1e-8
g[(xs<-.58)|(xs>2.)]=0
z=4.;T=.86;xe=.82;nb=pe.nb0*(1+z)**3;ne=xe*nb
H=pe.H0*np.sqrt(pe.Om_rad*(1+z)**4+pe.Om_m*(1+z)**3+1-pe.Om_m);wp=5.64e4*np.sqrt(ne)
rho=pe.Om_c_h2*pe.rho_c0_h2*(1+z)**3;elin=np.sqrt(nb*3*H/(np.pi*rho*wp))
E=elin*np.sqrt(2*rho/(ne*T));zr=pe.ZETA_1E4*(E/1e-4)**pe.ZETA_EXP
tau=1/(1.5*xe*T);B=1.25/(1.5*xe*pe.me_c2*zr);p=pe.ZETA_EXP
def closed(F):
    R=B*F**(2-p)
    return F*F*np.trapezoid(g/(1+R*g/np.pi),xs)/np.pi
F_closed=brentq(lambda F:closed(F)-1,1,100)
def evolve(F,thermal,rtol):
    b=B*F**(-p)
    def rhs(x,y):
        th=1+tau*max(y[0],0.) if thermal else 1.
        # Drive normalization E_DP uses thermal velocity; width evolves as theta^(-p/2).
        u=(x+b*y[0])*th**(p/2)
        return [F*F/np.pi*th**(p/2)*np.interp(u,xs,g,left=0,right=0)]
    sol=solve_ivp(rhs,(float(xs[0]),float(xs[-1])),[0.],method='DOP853',rtol=rtol,atol=rtol*1e-2,max_step=.02)
    assert sol.success
    return float(sol.y[0,-1])
F_ode_fixed=brentq(lambda F:evolve(F,False,2e-8)-1,1,100,xtol=2e-5)
F_ode_heat=brentq(lambda F:evolve(F,True,2e-8)-1,1,100,xtol=2e-5)
lya=dict(z=z,eps_lin=elin,E_lin=E,R_lin=B,tau=tau,F_closed=F_closed,
    F_ode_fixed=F_ode_fixed,F_ode_heating=F_ode_heat,
    budget_ratio_refined=evolve(F_ode_heat,True,2e-10),
    interpretation='Phenomenological sensitivity, not a kinetic plasma or a Lyman-alpha likelihood.')
save('lya_model_check.json',lya);print('Lya',lya,flush=True)

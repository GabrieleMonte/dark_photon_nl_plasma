"""Static scientific figure from this review's saved numerical evidence."""
from pathlib import Path
import os,json,sys
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'evidence';PROJECT=ROOT.parents[3]
os.environ['MPLBACKEND']='Agg'
os.environ['MPLCONFIGDIR']=str(PROJECT/'Full_Pipeline/Dec_27/Review_of_Existing/01_Gab_Repository/runtime/mplconfig')
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0,str(ROOT/'snapshot/python'))
import analysis as an
rows={r['label']:r for r in json.loads((OUT/'extended_sweeps.json').read_text())}
fig,axs=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
plt.rcParams.update({'font.size':10})
ax=axs[0,0]
for label,name,col in [('ext-Z2d-1D-w1e-8','1D, seed 0','#bd5438'),('cont-Z2d-w1e-8','2D, continued','#286e9d')]:
    r=an.load_verification(label)
    ax.plot(r['Delta']*1e3,r['Q_in']/r['Q_lin'],label=name,color=col)
ax.axvline(4,color='0.4',ls='--',lw=1,label='old endpoint')
ax.set(xlabel=r'Detuning $\Delta/\omega_p$ ($10^{-3}$)',ylabel=r'$Q_{in}/Q_{lin}$',
       title='A. The late 1D absorption was omitted',xlim=(-4,12),ylim=(0,.9))
ax.legend(fontsize=9)
ax=axs[0,1]
labels=['ext-Z2d-1D-w1e-8','ext-Z2d-1D-w1e-8-s1','ext-Z2d-1D-w1e-8-s2',
        'ext-Z2d-1D-w3e-9','ext-Z2d-1D-w3e-9-dt1']
x=np.arange(len(labels));old=[rows[k]['f_at_old_0p004'] for k in labels];new=[rows[k]['f_final'] for k in labels]
ax.vlines(x,old,new,color='0.6');ax.scatter(x,old,marker='o',facecolors='white',edgecolors='#286e9d',label='old endpoint')
ax.scatter(x,new,color='#bd5438',label='extended endpoint')
ax.set_xticks(x,['seed 0','seed 1','seed 2','dt 2','dt 1'])
ax.axvline(2.5,color='0.8',lw=1);ax.text(1,.42,r'$\dot\omega=10^{-8}$',ha='center',fontsize=9)
ax.text(3.5,.42,r'$\dot\omega=3\times10^{-9}$',ha='center',fontsize=9)
ax.set(ylabel=r'$Q_{in}/Q_{lin}$',title='B. Substantial numerical and seed sensitivity',ylim=(0,1.12))
ax.legend(loc='upper left',fontsize=9)
ax=axs[1,0]
rates=np.array([1e-8,3e-9,1e-9]);A=6.3e-4/np.sqrt(rates)
r=an.load_run('Zrev-2D')
rev=[r['Q_in'][-1]/(np.pi*r['E_DP']**2/(2*abs(r['wdot']))),rows['rev-w3e-9']['f_final'],rows['rev-w1e-9']['f_final']]
forward=[an.deposit_fraction(k) for k in ['Z2d-w1e-8','Z2d-w3e-9','Z2d-w1e-9']]
ax.plot(A,forward,'o-',color='#286e9d',label='forward, L=1024')
ax.plot(A,rev,'s-',color='#bd5438',label='reversed, L=512')
ax.axhline(.55934,ls=':',color='0.3',label='2D hold-profile area')
ax.set(xlabel=r'$A=6.3\times10^{-4}/\sqrt{|\dot\omega|}$',ylabel=r'$Q_{in}/Q_{lin}$',
       title='C. Direction difference decreases in these runs',ylim=(.25,.8))
ax.legend(fontsize=9)
ax=axs[1,1]
a=json.loads((OUT/'bound_anchor_sensitivity.json').read_text());sel=[r for r in a if r['z']==1e5]
for i,r in enumerate(sel):
    ax.plot([i-.14,i+.14],[r['F_using_generic_budget'],r['F_reanchored']],color='0.6')
    ax.scatter(i-.14,r['F_using_generic_budget'],facecolors='white',edgecolors='#286e9d',s=65,label='shared-budget F' if i==0 else None)
    ax.scatter(i+.14,r['F_reanchored'],color='#bd5438',s=65,label='re-anchored F' if i==0 else None)
    ax.text(i,1.48,f'{100*r["relative_F_change"]:+.1f}%',ha='center')
ax.set_xticks([0,1],['McDermott–Witte','Arias']);ax.set_xlim(-.5,1.5)
ax.set(ylabel=r'$F=\epsilon/\epsilon_{lin}$',title=r'D. Anchor sensitivity at $z=10^5$',ylim=(1.4,2.6))
ax.legend(fontsize=9)
for ax in axs.flat:ax.spines[['top','right']].set_visible(False);ax.grid(alpha=.16)
fig.savefig(OUT/'review_update.png',dpi=180)
fig.savefig(OUT/'review_update.svg')

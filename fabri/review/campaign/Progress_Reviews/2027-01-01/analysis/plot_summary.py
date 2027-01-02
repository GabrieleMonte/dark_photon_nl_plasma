"""Plot the audit from compact metrics alone; no heavy simulation data required."""
from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent;d=json.loads((OUT/'metrics.json').read_text())
fig,ax=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
keys=['D3_unshifted_twin','D3_unshifted_twin_dt1','D3_unshifted_twin_dt0.5'];dt=[2,1,.5]
ax[0,0].plot(dt,[d['runs'][k]['f'] for k in keys],'o-');ax[0,0].set(title='D3: absorption has not settled',xlabel='dt',ylabel='f')
ax[0,0].margins(y=.18)
for x,k,gpu in zip(dt,keys,['H200','H200','H100']):ax[0,0].annotate(gpu,(x,d['runs'][k]['f']),xytext=(0,9),textcoords='offset points',ha='center',fontsize=8)
ax[0,1].plot(dt,[100*d['runs'][k]['budget_fraction_last'] for k in keys],'o-');ax[0,1].axhline(.1,ls='--',color='k',label='0.1% target');ax[0,1].set(title='D3: budget improves',xlabel='dt',ylabel='Final budget error (%)');ax[0,1].legend()
for col,key,label in [(0,'c','c_core + c_wing'),(1,'Q_in_last','Q_in')]:
 for seed in range(4):ax[1,col].plot([.5,.25],[d['L1_pairs'][str(t)][key]['values'][seed] for t in (.5,.25)],'o-',label=f'seed {seed}')
 ax[1,col].plot([.5,.25],[d['L1_pairs'][str(t)][key]['mean'] for t in (.5,.25)],'ks--',label='mean')
 ax[1,col].set(title='L1: matched fine-step ensembles',xlabel='dt',ylabel=label,xticks=[.25,.5]);ax[1,col].legend(fontsize=8)
fig.savefig(OUT/'summary.png',dpi=170);fig.savefig(OUT/'summary.pdf');plt.close(fig)

from pathlib import Path
import json,hashlib,numpy as np
ROOT=Path(__file__).resolve().parents[3];OUT=Path(__file__).resolve().parent
rows={};data={}
for group in ['A','B','L1','D','E','Followups/2026-12-30','Followups/2026-12-30_0915','Followups/2026-12-31_accuracy','Followups/2026-12-31_ensemble','Followups/2027-01-01_progression']:
 for p in sorted((ROOT/group/'runs').glob('*/attempt001/results/result.npz')):
  case=p.parents[2].name;run=p.parent.parent
  manifest=json.loads((p.parent/'manifest.json').read_text());assert manifest==json.loads((run/'manifest.json').read_text())
  cfg=manifest['case'];assert cfg==json.loads((p.parent/'config.json').read_text())
  assert (p.parent/'exit_code.txt').read_text().strip()=='0'
  with np.load(p,allow_pickle=False) as f:z={k:f[k] for k in f.files}
  if 'config_hash' in z:assert str(z['config_hash'])==hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest()
  t=z['t'];assert np.all(np.diff(t)>0)
  keys=[k for k in ('t','W0','Ws','P_in','P_loss','Q_in','Q_loss','budget_err','theta','Q_num','budget_res','K_e','K_i','U') if k in z]
  assert all(np.isfinite(z[k]).all() for k in keys)
  status=json.loads((p.parent/'status.json').read_text());q=float(z['Q_in'][-1]);late=t>=.9*t[-1]
  r={'group':group,'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'verified':True,'status':status,
   't_last':float(t[-1]),'Q_in_last':q,'late_work_range':float(np.ptp(z['Q_in'][late])/abs(q)),
   'budget_fraction_last':float(abs(z['budget_err'][-1])/abs(q))}
  if 'c_core' in z:
   c=float(z['rel_shift']*(z['theta_end']-z['theta_sw'])/z['zeta0']);assert abs(c-float(z['c_core']+z['c_wing']))<1e-12
   r.update(c=c,dt=float(z['dt']),seed=int(z['seed']))
  if case.startswith('B2'):
   q=float(z['Q_in_local'][-1]);r['local_budget_fraction']=float(abs(z['budget_err_local'][-1])/abs(q))
   windows=[]
   for a,b in [(150000,300000),(150000,225000),(225000,300000)]:
    ix=(t>a)&(t<=b);windows.append({'P':float(z['P_in'][ix].mean()),'W0':float(z['W0'][ix].mean())})
   r['windows']=windows;r['power_drift']=abs(windows[1]['P']-windows[2]['P'])/abs(windows[0]['P'])
  if case.startswith('D') and 'theta' in z:
   h=float(z['heat_capacity'])*(z['theta']-1)+z['Q_cool']-z['Q_loss']
   r.update(f=float(q/z['Q_lin']),theta_peak=float(z['theta'].max()),heat_final_over_loss=float(h[-1]/z['Q_loss'][-1]),budget_signed=float(z['budget_err'][-1]),max_budget_over_Q=float(abs(z['budget_err']).max()/abs(q)))
  rows[case]=r;data[case]=z
assert len(rows)==45,len(rows)
l1={}
for dt in (2.,1.,.5,.25):
 pair=[rows[f'L1_0_A3.3_dt{dt:g}_seed{s}'] for s in (range(4) if dt in (.5,.25) else range(2))]
 l1[str(dt)]={k:{'values':[v[k] for v in pair],'mean':float(np.mean([v[k] for v in pair])),'sd':float(np.std([v[k] for v in pair],ddof=1))} for k in ('c','Q_in_last')}
b0=rows['B2_x+1.00'];b1=rows['B2_x+1.00_dt1']
bcomp={'power_change':b1['windows'][0]['P']/b0['windows'][0]['P']-1,'dt2_drift':b0['power_drift'],'dt1_drift':b1['power_drift'],'dt2_local_budget':b0['local_budget_fraction'],'dt1_local_budget':b1['local_budget_fraction']}
e={}
for label,cases,qlin in [('P1',['E1_P1_seed1','E2_P1_seed2'],np.pi*1e-8/(2e-8)),('H3',['E3_H3_seed1'],np.pi*9e-8/(2e-8))]:
 with np.load(ROOT/'E/inputs/controls'/f'{label}.npz') as z:f0=float(z['Q_in'][-1]/qlin)
 fs=[f0]+[rows[c]['status']['f'] for c in cases];e[label]={'f':[float(x) for x in fs],'mean':float(np.mean(fs)),'sample_sd':float(np.std(fs,ddof=1)),'historical_seed_zero':True}
paired={}
for key in ('c','Q_in_last'):
 a=np.array(l1['0.5'][key]['values']);b=np.array(l1['0.25'][key]['values']);diff=b-a
 paired[key]={'coarse':a.tolist(),'fine':b.tolist(),'paired_changes':diff.tolist(),'mean_relative_change':float(b.mean()/a.mean()-1),'paired_mean':float(diff.mean()),'paired_sample_sd':float(diff.std(ddof=1)),'paired_sem':float(diff.std(ddof=1)/2),'illustrative_t95_interval_relative_to_coarse_mean':((diff.mean()+np.array([-1.,1.])*3.182446305284263*diff.std(ddof=1)/2)/a.mean()).tolist(),'interval_caveat':'Illustrative Student t interval assumes independent approximately normal seed-pair differences. n=4 is too small to establish those assumptions; not a certified numerical-error interval.'}
result={'L1_paired':paired,'completed_count':len(rows),'runs':rows,'L1_pairs':l1,'B_comparison':bcomp,'E_seeds':e}
(OUT/'metrics.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='runs'},indent=2))
for k in ['D1_unshifted_twin_dt1','D3_unshifted_twin','D3_unshifted_twin_dt1','D3_unshifted_twin_dt0.5']:print(k,json.dumps(rows[k],indent=2))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
for k in ['D1_unshifted_twin_dt1','D3_unshifted_twin','D3_unshifted_twin_dt1','D3_unshifted_twin_dt0.5']:
 z=data[k];ax[0,0].plot(z['t'],z['theta'],label=k);ax[0,1].plot(z['t'],100*z['budget_err']/abs(z['Q_in'][-1]),label=k)
ax[0,0].set(title='Completed twins: temperature',xlabel='t',ylabel='theta');ax[0,0].legend(fontsize=8)
ax[0,1].axhline(.1,color='k',ls=':');ax[0,1].axhline(-.1,color='k',ls=':');ax[0,1].set(title='Wave-budget residual',xlabel='t',ylabel='% of final work')
for seed in range(4):
 steps=(2.,1.,.5,.25) if seed<2 else (.5,.25)
 ax[1,0].plot(steps,[l1[str(dt)]['c']['values'][seed] for dt in steps],'o-',label=f'seed {seed}')
ax[1,0].set(title='L1 timestep/seed comparison',xlabel='dt',ylabel='c_core + c_wing');ax[1,0].legend()
for label,v in e.items():ax[1,1].plot(range(len(v['f'])),v['f'],'o-',label=label)
ax[1,1].set(title='Kinetic absorption (seed 0 historical)',xlabel='seed',ylabel='f',xticks=[0,1,2]);ax[1,1].legend()
fig.savefig(OUT/'review.png',dpi=170);fig.savefig(OUT/'review.pdf');plt.close(fig)

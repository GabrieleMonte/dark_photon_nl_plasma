"""Recompute the handoff from portable diagnostic tables. No scheduler or staging access.
Run: python fabri/python/reproduce.py [--snapshots]
"""
from pathlib import Path
import argparse,csv,json,hashlib,math,os
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.work/matplotlib'))
import numpy as np

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
 return h.hexdigest()
def load_file(rel):
 p=ROOT/rel
 if p.read_bytes()[:40].startswith(b'version https://git-lfs.github.com'):
  raise RuntimeError('Git LFS pointer: fetch the fabri data first; see data/README.md: '+rel)
 with np.load(p,allow_pickle=False) as z:return {k:z[k] for k in z.files}
def stat(a):
 a=np.array(a,float);return {'values':a.tolist(),'n':len(a),'mean':float(a.mean()),'sample_sd':float(a.std(ddof=1))}
def audit():
 manifest=json.loads((ROOT/'data/manifest.json').read_text());reference=json.loads((ROOT/'data/validation/source_metrics.json').read_text());runs={};arrays={}
 assert len(manifest)==45
 for r in manifest:
  p=ROOT/r['file'];assert sha(p)==r['sha256'],r['case'];z=load_file(r['file']);record=ROOT/r['record'];s=json.loads((record/'results/status.json').read_text());cfg=json.loads((record/'results/config.json').read_text());m=json.loads((record/'results/manifest.json').read_text())
  assert m==json.loads((record/'manifest.json').read_text());assert cfg==m['case'];assert (record/'results/exit_code.txt').read_text().strip()=='0'
  if 'config_hash' in z:assert str(z['config_hash'])==hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest()
  assert np.all(np.diff(z['t'])>0)
  for k in ('t','Q_in','Q_loss','W0','Ws','theta','budget_err','Q_num','budget_res'):
   if k in z:assert np.all(np.isfinite(z[k])),(r['case'],k)
  q=float(z['Q_in'][-1]);v={'case':r['case'],'family':r['family'],'Q_in':q,'t_last':float(z['t'][-1]),'late_work_fraction':float(np.ptp(z['Q_in'][z['t']>=.9*z['t'][-1]])/abs(q))}
  old=reference['runs'][r['case']];assert math.isclose(q,old['Q_in_last'],rel_tol=1e-13)
  if r['family']=='E':
   v['new_budget_signed_fraction']=float(z['budget_res'][-1]/abs(q));v['numerical_heating_fraction']=float(z['Q_num'][-1]/abs(q))
   assert math.isclose(v['new_budget_signed_fraction'],s['new_budget_res_over_abs_Q'],rel_tol=1e-12,abs_tol=1e-15)
  else:
   local='Q_in_local' in z
   v['budget_fraction']=float(abs(z['budget_err_local' if local else 'budget_err'][-1])/abs(z['Q_in_local' if local else 'Q_in'][-1]));v['budget_basis']='hot-hold local increments' if local else 'whole stored trajectory'
  if 'Q_lin' in z:v['f']=float(q/z['Q_lin'])
  if 'c_core' in z:
   v.update(c_core=float(z['c_core']),c_wing=float(z['c_wing']),c=float(z['c_core']+z['c_wing']),dt=float(z['dt']),seed=int(z['seed']),A_eff=float(z['A_eff']),stage2_end=str(z['stage2_end']))
   assert math.isclose(v['c'],float(z['rel_shift']*(z['theta_end']-z['theta_sw'])/z['zeta0']),rel_tol=1e-13)
   assert math.isclose(v['c'],old['c'],rel_tol=1e-13)
  if r['family']=='D':v['theta_peak']=float(z['theta'].max())
  runs[r['case']]=v;arrays[r['case']]=z
 controls=json.loads((ROOT/'data/controls/manifest.json').read_text())
 for c in controls:assert sha(ROOT/c['file'])==c['sha256']
 def control(f,n):return load_file(f'data/controls/{f}/{n}.npz')
 A=stat([float(control('A','ZA40')['Q_in'][-1]/(np.pi*1e-8/(4e-10)))]+[runs[f'A1_ZA40_seed{s}']['f'] for s in (1,2)])
 E={name:stat([float(control('E',name)['Q_in'][-1]/qlin)]+[runs[c]['f'] for c in cases]) for name,qlin,cases in [('P1',np.pi*1e-8/2e-8,['E1_P1_seed1','E2_P1_seed2']),('H3',np.pi*9e-8/2e-8,['E3_H3_seed1'])]}
 L={str(a):{k:stat([runs[f'L1_{0 if a==3.3 else 1}_A{a:g}_dt0.25_seed{s}'][k] for s in range(n)]) for k in ('c','c_core','c_wing','Q_in')} for a,n in [(3.3,4),(10,2)]}
 L['mean_change']=L['10']['c']['mean']/L['3.3']['c']['mean']-1
 dc=['D3_unshifted_twin_dt0.5','D3_unshifted_twin_dt0.5_seed1','D3_unshifted_twin_dt0.25_seed0','D3_unshifted_twin_dt0.25_seed1']
 D={'dt0.5':stat([runs[c]['f'] for c in dc[:2]]),'dt0.25':stat([runs[c]['f'] for c in dc[2:]])};D['mean_change']=D['dt0.25']['mean']/D['dt0.5']['mean']-1
 B={}
 for c in ['B2_x+1.00','B2_x+1.00_dt1']:
  z=arrays[c];t=z['t'];p=float(z['P_in'][(t>150000)&(t<=300000)].mean());p1=float(z['P_in'][(t>150000)&(t<=225000)].mean());p2=float(z['P_in'][(t>225000)&(t<=300000)].mean())
  B[c]={'mean_power':p,'half_window_difference_fraction':abs(p1-p2)/abs(p),'local_budget_fraction':runs[c]['budget_fraction']}
 B['mean_power_change']=B['B2_x+1.00_dt1']['mean_power']/B['B2_x+1.00']['mean_power']-1
 out={'completed_count':45,'family_counts':{f:sum(r['family']==f for r in manifest) for f in ('A','B','L1','D','E')},'A_slow_seeds':A,'E_seeds':E,'L1':L,'D3':D,'B':B,'runs':runs,'scope':'Successful execution, arithmetic and source consistency; no certification of full convergence or cosmological constraints.'}
 expected=json.loads((ROOT/'data/validation/source_comparisons.json').read_text());assert math.isclose(L['mean_change'],expected['L1']['total_mean_relative_change'],abs_tol=1e-14);assert math.isclose(D['mean_change'],expected['D3']['mean_relative_change'],abs_tol=1e-14)
 return out,arrays

def snapshots():
 entries=json.loads((ROOT/'data/snapshots/manifest.json').read_text());summary={};old=json.loads((ROOT/'data/validation/source_comparisons.json').read_text())
 for r in entries:
  assert sha(ROOT/r['file'])==r['sha256'];z=load_file(r['file']);hist=load_file('data/tables/'+r['case']+'.npz');N=z['snap_nu'].shape[-1];mode=np.fft.fftfreq(N)*N;rad=np.hypot(mode[:,None],mode[None,:]);theta=np.interp(z['snap_t'],hist['t'],hist['theta']);low1=(rad>0)&(rad<=1.01);low2=(rad>0)&(rad<=2.01);vals=[]
  for nu in z['snap_nu']:
   assert np.isfinite(nu).all();power=abs(np.fft.fft2(nu-nu.mean()))**2;total=float(power.sum());vals.append([float(power[low1].sum()/max(total,1e-300)),float(power[low2].sum()/max(total,1e-300))])
  hot=np.array(vals)[theta>=.5*max(theta)];v={'hot_density_fundamental_max':float(hot[:,0].max()),'hot_density_modes_le2_max':float(hot[:,1].max()),'hot_snapshot_count':len(hot)}
  ref=next(x for x in old['snapshot_flags'].values() if x['snapshot_member_sha256']==r['sha256'])
  for k in v:assert math.isclose(v[k],ref[k],rel_tol=1e-7,abs_tol=1e-9),(r['case'],k)
  summary[r['case']]=v
 return summary

def plot(out,arrays):
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 fig,ax=plt.subplots(2,2,figsize=(10.5,7.5),constrained_layout=True)
 L=out['L1']
 for x,a in enumerate(['3.3','10']):
  ax[0,0].bar(x,L[a]['c_core']['mean'],color='#336b92',label='core' if x==0 else None);ax[0,0].bar(x,L[a]['c_wing']['mean'],bottom=L[a]['c_core']['mean'],color='#d48739',label='wing' if x==0 else None)
  ax[0,0].plot(np.linspace(x-.1,x+.1,L[a]['c']['n']),L[a]['c']['values'],'ko',ms=4)
 ax[0,0].set(xticks=[0,1],xticklabels=['3.3 (n=4)','10 (n=2)'],xlabel='A_eff',ylabel='c',title='L1: core endpoint imposes c_core ≈ 1.8');ax[0,0].legend()
 for s in range(2):ax[0,1].plot([.5,.25],[out['D3']['dt0.5']['values'][s],out['D3']['dt0.25']['values'][s]],'o-',label=f'seed {s}')
 ax[0,1].set(xlabel='dt',ylabel='f',title='D3: absorption has not converged');ax[0,1].legend()
 for x,(label,v) in enumerate([('A: ZA40',out['A_slow_seeds']),('E: P1',out['E_seeds']['P1']),('E: H3',out['E_seeds']['H3'])]):
  ax[1,0].plot(np.linspace(x-.08,x+.08,v['n']),v['values'],'o');ax[1,0].plot(x,v['mean'],'k_',ms=18)
 ax[1,0].set(xticks=[0,1,2],xticklabels=['A: ZA40','E: P1','E: H3'],ylabel='f',title='Seed samples (seed 0 historical; settings differ)')
 for c,label in [('B2_x+1.00','dt=2'),('B2_x+1.00_dt1','dt=1')]:
  z=arrays[c];t=z['t'];width=15000.;edges=np.arange(150000.,300000.+width,width);xs=[];ys=[]
  for a,b in zip(edges[:-1],edges[1:]):
   mask=(t>a)&(t<=b);xs.append((a+b)/2000);ys.append(float(z['P_in'][mask].mean())*1e6)
  ax[1,1].plot(xs,ys,'o-',label=label)
 ax[1,1].set(xlabel='time / 1000',ylabel='mean P_in × 10⁶',title='B hot x=+1: averaging and timestep sensitivity');ax[1,1].legend()
 for a in ax.flat:a.grid(alpha=.15)
 (ROOT/'figures').mkdir(exist_ok=True);fig.savefig(ROOT/'figures/00_campaign_overview_v1.png',dpi=160);fig.savefig(ROOT/'figures/00_campaign_overview_v1.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(fig)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--snapshots',action='store_true');args=p.parse_args();out,arrays=audit()
 if args.snapshots:out['snapshot_reproduction']=snapshots()
 (ROOT/'data/validation/reproduced_metrics.json').write_text(json.dumps(out,indent=2)+'\n');plot(out,arrays)
 print('PASS: 45 histories, historical controls, configuration provenance and headline arithmetic.')
 if args.snapshots:print('PASS: all four optional snapshot files reproduce the published spatial flags.')
 print(json.dumps({k:v for k,v in out.items() if k not in ('runs','L1')},indent=2))

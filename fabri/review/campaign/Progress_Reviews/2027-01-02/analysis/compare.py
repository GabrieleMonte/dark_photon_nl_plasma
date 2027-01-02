from pathlib import Path
import json, numpy as np, tarfile, io, hashlib
ROOT=Path(__file__).resolve().parents[3];OUT=Path(__file__).resolve().parent
m=json.loads((OUT/'metrics.json').read_text());runs=m['runs'];out={}
def stat(a):
 a=np.array(a,float);return {'values':a.tolist(),'n':len(a),'mean':float(a.mean()),'sample_sd':float(a.std(ddof=1))}
l1={}
for A,seeds in [(3.3,range(4)),(10,range(2))]:
 rr=[runs[f'L1_{0 if A==3.3 else 1}_A{A:g}_dt0.25_seed{s}'] for s in seeds]
 l1[str(A)]={k:stat([r['status'][k] for r in rr]) for k in ('c_core','c_wing','c_total','Q_in')}
l1['total_mean_relative_change']=l1['10']['c_total']['mean']/l1['3.3']['c_total']['mean']-1
l1['same_seeds_relative_changes']=[runs[f'L1_1_A10_dt0.25_seed{s}']['c']/runs[f'L1_0_A3.3_dt0.25_seed{s}']['c']-1 for s in range(2)]
l1['same_seeds_mean_change']=l1['10']['c_total']['mean']/np.mean(l1['3.3']['c_total']['values'][:2])-1
l1['conditional_epsilon_multiplier_p0p70']=(l1['3.3']['c_total']['mean']/l1['10']['c_total']['mean'])**(1/.70)
l1['interpretation']='Exploratory staged-design comparison; not a calibrated physical asymptote or final bound. Core near 1.8 is imposed by stage-2 endpoints.'
out['L1']=l1
cases={'.5_s0':'D3_unshifted_twin_dt0.5','.5_s1':'D3_unshifted_twin_dt0.5_seed1','.25_s0':'D3_unshifted_twin_dt0.25_seed0','.25_s1':'D3_unshifted_twin_dt0.25_seed1'}
d={}
for key,case in cases.items():
 r=runs[case];d[key]={k:r[k] for k in ('f','theta_peak','budget_fraction_last','max_budget_over_Q','late_work_range')}
 d[key]['wall_seconds']=r['status']['wall_seconds'];d[key]['path']=r['path']
d['coarse']=stat([d['.5_s0']['f'],d['.5_s1']['f']]);d['fine']=stat([d['.25_s0']['f'],d['.25_s1']['f']]);d['mean_relative_change']=d['fine']['mean']/d['coarse']['mean']-1
d['paired_relative_changes']=[d[f'.25_s{s}']['f']/d[f'.5_s{s}']['f']-1 for s in range(2)]
d['interpretation']='Both paired differences positive, but n=2 is insufficient to distinguish systematic timestep bias from chaotic seed scatter or establish ensemble precision.'
out['D3']=d
# Read archived density/intensity snapshots, without extracting or altering heavy outputs.
# They are strided, not anti-aliased full E-field spectra: useful flags only.
spectra={}
for key,case in cases.items():
 p=ROOT/runs[case]['path'];archive=next(p.parent.parent.glob('results_*.tar'))
 with tarfile.open(archive) as tf:
  member=next(x for x in tf.getmembers() if x.name.endswith('_snaps.npz') and '/production/native/' in x.name)
  raw=tf.extractfile(member).read()
 with np.load(io.BytesIO(raw),allow_pickle=False) as z:
  t=z['snap_t'];nu=z['snap_nu'];inten=z['snap_I'];N=nu.shape[-1]
  modes=np.fft.fftfreq(N)*N;rad=np.hypot(modes[:,None],modes[None,:]);low1=(rad>0)&(rad<=1.01);low2=(rad>0)&(rad<=2.01)
  with np.load(p,allow_pickle=False) as hist:
   theta=np.interp(t,hist['t'],hist['theta']);ws=np.interp(t,hist['t'],hist['Ws'])
  series=[]
  for i in range(len(t)):
   fields={}
   for name,arr in [('density',nu[i]),('intensity',inten[i])]:
    power=np.abs(np.fft.fft2(arr-arr.mean()))**2;total=float(power.sum())
    fields[name]={'fundamental_fraction':float(power[low1].sum()/max(total,1e-300)),'modes_le2_fraction':float(power[low2].sum()/max(total,1e-300)),'shell_peak':int(np.argmax(np.bincount(np.floor(rad).astype(int).ravel(),weights=power.ravel())[1:])+1)}
   series.append({'t':float(t[i]),'theta':float(theta[i]),'Ws':float(ws[i]),**fields})
  hot=[r for r in series if r['theta']>=.5*max(theta)]
  spectra[key]={'archive':str(archive.relative_to(ROOT)),'member':member.name,'snapshot_member_sha256':hashlib.sha256(raw).hexdigest(),'snapshot_shape':list(nu.shape),'actual_N':1536,'stride':1536//N,'caveat':'Strided density and intensity, not E sideband spectrum; aliasing and sparse snapshot times prevent spatial certification.', 'hot_snapshot_count':len(hot),'hot_density_fundamental_max':max(r['density']['fundamental_fraction'] for r in hot),'hot_density_modes_le2_max':max(r['density']['modes_le2_fraction'] for r in hot),'near_peak':series[int(np.argmax(theta))], 'series':series}
out['snapshot_flags']=spectra
(OUT/'comparisons.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='snapshot_flags'},indent=2))
for k,v in spectra.items(): print(k,json.dumps({kk:vv for kk,vv in v.items() if kk!='series'},indent=2))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
for seed in range(2):
 ax[0,0].plot([.5,.25],[d[f'.5_s{seed}']['f'],d[f'.25_s{seed}']['f']],'o-',label=f'seed {seed}')
ax[0,0].set(xlabel='dt',ylabel='f',title='D3: matched H100-family trajectories');ax[0,0].legend()
for key,case in cases.items():
 with np.load(ROOT/runs[case]['path']) as z: ax[0,1].plot(z['t']/1000,z['theta'],label=key)
ax[0,1].set(xlabel='time / 1000',ylabel='theta',title='D3 thermal histories');ax[0,1].legend()
for x,A in enumerate(['3.3','10']):
 a=l1[A];ax[1,0].bar(x,a['c_core']['mean'],label='core' if x==0 else None,color='#3274a1');ax[1,0].bar(x,a['c_wing']['mean'],bottom=a['c_core']['mean'],label='wing' if x==0 else None,color='#e1812c')
 ax[1,0].plot(np.linspace(x-.1,x+.1,len(a['c_total']['values'])),a['c_total']['values'],'ko',ms=4)
ax[1,0].set(xticks=[0,1],xticklabels=['3.3 (n=4)','10 (n=2)'],xlabel='A_eff',ylabel='c',title='L1: core endpoint fixes c near 1.8');ax[1,0].legend()
for key,spec in spectra.items():
 rows=spec['series'];ax[1,1].plot([r['t']/1000 for r in rows],[r['density']['modes_le2_fraction'] for r in rows],label=key)
ax[1,1].set(xlabel='time / 1000',ylabel='density variance fraction',title='D3 lowest modes (strided snapshots; flags only)');ax[1,1].legend()
fig.savefig(OUT/'summary.png',dpi=170);fig.savefig(OUT/'summary.pdf');plt.close(fig)

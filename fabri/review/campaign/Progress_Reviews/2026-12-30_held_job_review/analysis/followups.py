"""Independent validation and comparisons of newly returned L1 results and slow A seeds."""
from pathlib import Path
import json,hashlib,numpy as np
ROOT=Path(__file__).resolve().parents[3];OUT=Path(__file__).resolve().parent
report=json.loads((OUT/'metrics.json').read_text());new={}
def read(p):
    with np.load(p,allow_pickle=False) as z:return {k:z[k] for k in z.files}
for p in sorted((ROOT/'Followups/2026-12-30/runs').glob('L1*/attempt001/results/result.npz')):
    z=read(p);run=p.parent.parent;case=run.parent.name
    manifest=json.loads((p.parent/'manifest.json').read_text())
    assert manifest==json.loads((run/'manifest.json').read_text())
    cfg=manifest['case'];assert cfg==json.loads((p.parent/'config.json').read_text())
    assert (p.parent/'exit_code.txt').read_text().strip()=='0'
    if 'config_hash' in z:assert str(z['config_hash'])==hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest()
    keys=['t','W0','Ws','P_in','P_loss','Q_in','Q_loss','budget_err']
    assert all(np.isfinite(z[k]).all() for k in keys) and np.all(np.diff(z['t'])>0)
    t=z['t'];late=t>=.9*t[-1];Q=float(z['Q_in'][-1]);den=max(abs(Q),1e-30)
    r={'manifest_matches':True,'exit_code':0,'finite_ordered_history':True,
       'result_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'t_final':float(t[-1]),
       'Q_in':Q,'budget_fraction':float(abs(z['budget_err'][-1])/den),
       'late_work_range':float(np.ptp(z['Q_in'][late])/den),
       'status':json.loads((p.parent/'status.json').read_text())}
    if 'c_core' in z:
        assert float(z['dt'])==float(cfg['env']['SL_DT']) and int(z['seed'])==int(cfg['env']['SL_SEED'])
        cc=float(z['rel_shift']*(z['theta_end2']-z['theta_sw'])/z['zeta0'])
        cw=float(z['rel_shift']*(z['theta_end']-z['theta_end2'])/z['zeta0'])
        assert abs(cc-float(z['c_core']))<1e-12 and abs(cw-float(z['c_wing']))<1e-12
        heat=float(z['heat_capacity'])*(z['theta']-1)+z['Q_cool']-z['Q_loss']
        r.update(dt=float(z['dt']),seed=int(z['seed']),c_core=cc,c_wing=cw,c_total=cc+cw,
           heat_final_fraction=float(heat[-1]/z['Q_loss'][-1]),stage2_end=str(z['stage2_end']))
    else:
        assert t[-1]==cfg['reference_case'][7]
        windows=[]
        for a,b in ((15000,30000),(15000,22500),(22500,30000)):
            ix=(t>a)&(t<=b)
            windows.append({'start':a,'end':b,'P':float(z['P_in'][ix].mean()),
                'zeta':float(z['E_DP']/(2*np.sqrt(z['W0'][ix].mean())))})
        r.update(fixed_windows=windows,Ti_over_Te=float(z['Ti_over_Te']))
        r['two_half_power_drift']=abs(windows[1]['P']-windows[2]['P'])/abs(windows[0]['P'])
        r['two_half_zeta_drift']=abs(windows[1]['zeta']-windows[2]['zeta'])/abs(windows[0]['zeta'])
    new[case]=r
slow=[]
old=read(ROOT/'A/inputs/controls/ZA40.npz')
slow.append({'seed':0,'source':'historical Gab control','f':float(old['Q_in'][-1]/(np.pi*1e-8/(2*2e-10)))})
for seed in (1,2):
    r=report['A'][f'A1_ZA40_seed{seed}'];slow.append({'seed':seed,'source':'new campaign','f':r['f'],'budget_fraction':r['budget_fraction'],'late_work_range':r['late_work_range']})
fs=np.array([r['f'] for r in slow])
slow_summary={'cases':slow,'mean':float(fs.mean()),'sample_sd':float(fs.std(ddof=1)),
  'scope':'Three seeds including a historical seed-zero runtime. Scatter is not a systematic-error or continuum-convergence estimate.'}
staged=[]
for dt in (2.,1.,.5):
    for seed in (0,1):
        key=f'L1_0_A3.3_dt{dt:g}_seed{seed}';r=(report['L1']|new).get(key)
        if r:staged.append({'dt':dt,'seed':seed,**{k:r[k] for k in ('c_total','Q_in','budget_fraction')}})
fine=new['L1_0_A3.3_dt0.5_seed0'];coarse=report['L1']['L1_0_A3.3_dt1_seed0']
changes={k:float(fine[k]/coarse[k]-1) for k in ('c_total','Q_in')}
fixed0=new['L1_5_TiTe0.5_seed0_dt1'];fixed1=new['L1_5_TiTe1_seed0_dt1']
fixed={'zeta_ratio_TiTe0.5_over_1':fixed0['fixed_windows'][0]['zeta']/fixed1['fixed_windows'][0]['zeta'],
       'power_ratio_TiTe0.5_over_1':fixed0['fixed_windows'][0]['P']/fixed1['fixed_windows'][0]['P'],
       'scope':'Matched finite late-half windows, not a demonstrated stationary linewidth calibration.'}
out={'new_L1':new,'slow_A':slow_summary,'L1_timestep_seed_table':staged,
     'L1_seed0_dt1_to_half':changes,'fixed_TiTe':fixed}
(OUT/'followup_metrics.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,3,figsize=(13,4),constrained_layout=True)
for seed in (0,1):
    rows=[r for r in staged if r['seed']==seed]
    ax[0].plot([r['dt'] for r in rows],[r['c_total'] for r in rows],'o-',label=f'seed {seed}')
ax[0].set(xlabel='dt',ylabel='c_core + c_wing',title='L1: nonmonotonic timestep response');ax[0].legend()
ax[1].plot([r['seed'] for r in slow],[r['f'] for r in slow],'o');ax[1].axhline(fs.mean(),color='gray',ls=':')
ax[1].set(xlabel='Seed (0 historical)',ylabel='f',title='A1: slow-sweep seed comparison',xticks=[0,1,2])
with np.load(OUT.parent/'D1_partial_history.npz') as z:ax[2].plot(z['t'],z['theta'])
stability=json.loads((ROOT/'Followups/2026-12-30_0915/qualification/ion_stability.json').read_text())
ax[2].axhline(stability['theta_limits']['dt2'],color='r',ls='--',label='dt=2 linear ion limit')
ax[2].set(xlabel='t',ylabel='theta',title='Failed D1: saved prefix only');ax[2].legend(fontsize=8)
fig.savefig(OUT/'new_results.png',dpi=170);fig.savefig(OUT/'new_results.pdf');plt.close(fig)

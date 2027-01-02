"""Independent review of returned production histories; does not alter scientific outputs."""
from pathlib import Path
import json,hashlib,numpy as np
ROOT=Path(__file__).resolve().parents[3];OUT=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):
    with np.load(p,allow_pickle=False) as z:return {k:z[k] for k in z.files}
def metric(z):
    t=z['t'];q=z['Q_in'];late=t>=t[0]+.9*(t[-1]-t[0]);den=max(abs(float(q[-1])),1e-30)
    return dict(t_final=float(t[-1]),rows=len(t),ordered=bool(np.all(np.diff(t)>0)),
        finite=all(np.isfinite(z[k]).all() for k in ('t','W0','Ws','P_in','P_loss','Q_in','Q_loss','budget_err')),
        Q_in=float(q[-1]),budget_fraction=float(abs(z['budget_err'][-1])/den),
        max_budget_over_final_work=float(abs(z['budget_err']).max()/den),
        late_power_fraction=float(abs(z['P_in'][late]).max()/max(abs(z['P_in']).max(),1e-30)),
        late_work_range=float(np.ptp(q[late])/den))
report={};data={}
for family in ('A','B','L1','D','E'):
    report[family]={};data[family]={}
    for p in sorted((ROOT/family/'runs').glob('*/attempt001/results/result.npz')):
        run=p.parent.parent;case=run.parent.name;z=load(p);data[family][case]=z;r=metric(z)
        manifest=json.loads((p.parent/'manifest.json').read_text());original=json.loads((run/'manifest.json').read_text())
        assert manifest==original and json.loads((p.parent/'config.json').read_text())==manifest['case']
        assert (p.parent/'exit_code.txt').read_text().strip()=='0'
        r.update(result_sha256=sha(p),manifest_matches=True,status=json.loads((p.parent/'status.json').read_text()))
        if 'config_hash' in z:assert str(z['config_hash'])==hashlib.sha256(json.dumps(manifest['case'],sort_keys=True).encode()).hexdigest()
        assert r['finite'] and r['ordered'];report[family][case]=r
        if family in ('A','D'):
            assert abs(r['t_final']-manifest['case']['reference_case'][7])<1e-8
            r['f']=float(z['Q_in'][-1]/z['Q_lin'])
        if family=='D' or (family=='L1' and 'theta' in z):
            C=float(z['heat_capacity']);heat=C*(z['theta']-1)+z['Q_cool']-z['Q_loss'];den=max(abs(float(z['Q_loss'][-1])),1e-30)
            r.update(theta_peak=float(z['theta'].max()),heat_final_fraction=float(heat[-1]/den),heat_max_fraction=float(abs(heat).max()/den))
        if family=='L1' and 'c_core' in z:
            cc=float(z['rel_shift']*(z['theta_end2']-z['theta_sw'])/z['zeta0']);cw=float(z['rel_shift']*(z['theta_end']-z['theta_end2'])/z['zeta0'])
            assert abs(cc-float(z['c_core']))<1e-12 and abs(cw-float(z['c_wing']))<1e-12
            r.update(c_core=cc,c_wing=cw,c_total=cc+cw,stage2_end=str(z['stage2_end']),
                stage2_overshoot_linewidths=cc-(float(z['x_end2'])-float(z['x_sw'])),
                terminal_effective_detuning=float(z['Delta_eff'][-1]/z['zeta0']))
        if family=='L1' and 'c_core' not in z:
            windows=[]
            for a,b in ((15000,30000),(15000,22500),(22500,30000)):
                ix=(z['t']>a)&(z['t']<=b);windows.append(dict(start=a,end=b,P=float(z['P_in'][ix].mean()),zeta=float(z['E_DP']/(2*np.sqrt(z['W0'][ix].mean())))))
            r['fixed_windows']=windows
        if family=='B':
            cfg=manifest['case'];holdstart=float(z.get('t_ramp',0.));q=z['Q_in_local'];r['local_budget_fraction']=float(abs(z['budget_err_local'][-1])/max(abs(q[-1]),1e-30))
            # A diagnostic ignition threshold; inspect supplied lowest-mode histories too.
            lit=np.flatnonzero(z['Ws']>1e-4);ignition=float(z['t'][lit[0]]) if len(lit) else None
            start=max(holdstart+.5*cfg['hold_time'],(ignition+60000) if ignition is not None else holdstart)
            windows=[]
            for a,b in ((start,r['t_final']),(start,(start+r['t_final'])/2),((start+r['t_final'])/2,r['t_final'])):
                ix=(z['t']>a)&(z['t']<=b)
                windows.append(dict(start=a,end=b,rows=int(ix.sum()),P=float(z['P_in'][ix].mean()) if ix.any() else None,loss=float(z['P_loss'][ix].mean()) if ix.any() else None))
            r.update(Ws_final=float(z['Ws'][-1]),Ws_max=float(z['Ws'].max()),ignition_proxy_Ws_1e4=ignition,late_windows=windows,
                two_half_drift_fraction=abs(windows[1]['P']-windows[2]['P'])/max(abs(windows[0]['P']),1e-30) if windows[0]['P'] is not None else None)
            if 'P_blocks' in z:r['P_blocks']=z['P_blocks'].tolist()

base=report['D']['D0_Zrel10_baseline']['f'];report['D_comparison']={k:abs(v['f']/base-1) for k,v in report['D'].items()}
assert all(v<.03 for v in report['D_comparison'].values())
assert all(v['budget_fraction']<1e-3 and abs(v['heat_final_fraction'])<1e-6 and (v['late_work_range']<.01 or v['late_power_fraction']<.01) for v in report['D'].values())
q0=report['L1']['L1_0_A3.3_dt2_seed0'];q1=report['L1']['L1_0_A3.3_dt1_seed0']
report['L1_comparison']={k:dict(dt2=q0[k],dt1=q1[k],fractional_change=abs(q1[k]/q0[k]-1)) for k in ('c_total','c_core','c_wing','Q_in')}
pairs=[]
for seed in range(3):
    name='Zp'+(f'-s{seed}' if seed else '');old=load(ROOT/'A/inputs/controls'/(name+'.npz'))
    f0=float(old['Q_in'][-1]/(np.pi*1e-8/(2e-8)));f1=report['A'][f'A2_Zp_Ton_seed{seed}']['f']
    pairs.append(dict(seed=seed,abrupt=f0,smooth=f1,delta=f1-f0,old_endpoint_metrics=metric(old)))
d=np.array([v['delta'] for v in pairs]);report['A_pairs']={'pairs':pairs,'mean_delta':float(d.mean()),'sample_sd':float(d.std(ddof=1)),
    'mean_threshold_exceeded':bool(abs(d.mean())>.03),'individual_threshold_exceeded':bool((abs(d)>.03).any())}
(OUT/'metrics.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in data},indent=2))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axs=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
for name,z in data['D'].items():
    axs[0,0].plot(z['t'],z['Q_in']/z['Q_lin'],label=name.removeprefix('D0_Zrel10_'))
axs[0,0].set(title='D0: absorbed fraction',xlabel='t',ylabel='Q_in/Q_lin');axs[0,0].legend()
for name,z in data['L1'].items():
    if 'c_core' not in z:continue
    ix=z['t']>=z['t_sw1'];axs[0,1].plot(z['t'][ix]-z['t_sw1'],float(z['rel_shift']/z['zeta0'])*(z['theta'][ix]-z['theta_sw']),label=name.removeprefix('L1_0_A3.3_'))
axs[0,1].set(title='L1: slide after first switch',xlabel='t - t_switch',ylabel='c');axs[0,1].legend()
for name,z in data['B'].items():
    axs[1,0].plot(z['t'],z['budget_err_local']/max(abs(z['Q_in_local'][-1]),1e-30),label=name)
axs[1,0].axhline(-1e-3,color='k',ls=':');axs[1,0].set(title='B: local energy residual / final local work',xlabel='t',ylabel='Residual fraction');axs[1,0].legend(fontsize=7)
for p in pairs:axs[1,1].plot(['abrupt','smooth'],[p['abrupt'],p['smooth']],marker='o',label=f'seed {p["seed"]}')
axs[1,1].set(title='A2: matched seed absorption',ylabel='f');axs[1,1].legend()
fig.savefig(OUT/'review.png',dpi=160);fig.savefig(OUT/'review.pdf');plt.close(fig)

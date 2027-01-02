"""Run the pinned fixed-resonance driver with atomic scheduler checkpoints."""
from pathlib import Path
import sys,json,hashlib,time
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'reference/python'))
from zakharov import savez_atomic

def namespace(c,gpu,workdir):
    path=HERE/'reference/python/run_zakharov.py'
    source=path.read_text().split('# ---- main loop')[0]
    if c.get('qualification'):
        # Explicit test-only shorter chunk floor; physics/stepping code is unchanged.
        source=source.replace('max(1e4, T_end/N_CHUNKS)','max(200.0, T_end/N_CHUNKS)')
    ns={'__file__':str(path),'__name__':'reference_driver'}
    exec(compile(source,str(path),'exec'),ns)
    ns['RUN_DIR']=Path(workdir)/'native';ns['RUN_DIR'].mkdir(parents=True,exist_ok=True)
    ns['ARCHIVE_DIR']=ns['RUN_DIR'];ns['USE_GPU']=gpu
    if c.get('qualification'):ns.update(N_CHUNKS=3,N_SNAPS=6,PROGRESS_EVERY=0)
    else:
        case=c['reference_case']
        matches=[x for x in ns['CASES'] if x[0]=='Zh-TiTe0.5-fixed']
        assert len(matches)==1 and case[1:8]==list(matches[0][1:8]) and case[8]==1.
        expected={'Ti_over_Te':1. if c.get('local_matched_control') else .5,'seed':0}
        assert case[9]==expected, 'Case does not match fixed control specification'
    case=c['reference_case'];pars={**ns['DEFAULTS'],**case[9]}
    tag=ns['case_tag'](*case[1:6],pars)
    return ns,tag

def execute(c,gpu=True,workdir='.',stop_after_chunks=None):
    workdir=Path(workdir);workdir.mkdir(parents=True,exist_ok=True)
    ns,tag=namespace(c,gpu,workdir)
    checkpoint=workdir/'restart.npz';native=ns['RUN_DIR']
    config=json.dumps(c,sort_keys=True);chash=hashlib.sha256(config.encode()).hexdigest()
    ckpt=native/(tag+'.ckpt.npz');part=native/(tag+'_part.npz')
    previous_wall=0.;resumes=0;start_chunk=0
    if checkpoint.exists():
        with np.load(checkpoint,allow_pickle=False) as z:
            if str(z['config_hash'])!=chash:raise RuntimeError('Restart configuration hash mismatch')
            previous_wall=float(z['wall_seconds']);resumes=int(z['resumes'])+1
            start_chunk=int(z['part_ckpt_chunk'])
            savez_atomic(ckpt,**{k[6:]:z[k] for k in z.files if k.startswith('state_')})
            savez_atomic(part,**{k[5:]:z[k] for k in z.files if k.startswith('part_')})
            print(f'RESUME {c["case_id"]} t={float(z["state_t"])} chunk={start_chunk}',flush=True)
    started=time.monotonic();original=ns['savez_atomic'];last={}
    def save_part(path,**arrays):
        original(path,**arrays)
        assert Path(path)==part
        assert all(np.isfinite(arrays[k]).all() for k in ns['DrivenZakharov'].diag_keys)
        elapsed=previous_wall+time.monotonic()-started
        with np.load(ckpt) as z:
            assert float(z['t'])==float(arrays['ckpt_t'])
            savez_atomic(checkpoint,config_json=config,config_hash=chash,wall_seconds=elapsed,resumes=resumes,
                         **{'state_'+k:z[k] for k in z.files},**{'part_'+k:v for k,v in arrays.items()})
        last.clear();last.update(arrays)
        if elapsed>c['max_total_wall_seconds']:raise RuntimeError('Compute-time cap reached; state retained')
        if float(arrays['ckpt_t']) < c['reference_case'][7] and (
            time.monotonic()-started>=c['checkpoint_wall_seconds'] or
            (stop_after_chunks and int(arrays['ckpt_chunk'])-start_chunk>=stop_after_chunks)):
            raise SystemExit(85)
    ns['savez_atomic']=save_part
    ns['run_case'](*c['reference_case'][1:])
    # A retry from a final checkpoint has no further evolution. Recover the final history.
    if not last:
        with np.load(checkpoint) as z:last.update({k[5:]:z[k] for k in z.files if k.startswith('part_')})
    data={k:last[k] for k in ns['DrivenZakharov'].diag_keys}
    assert np.all(np.diff(data['t'])>0) and data['t'][-1]==c['reference_case'][7]
    case=c['reference_case'];assert case[5]==0.;Q=float(data['Q_in'][-1])
    savez_atomic(workdir/'result.npz',**data,config_json=config,config_hash=chash,Ti_over_Te=case[9]['Ti_over_Te'],
                 ndim=case[1],N=case[2],L=case[3],E_DP=case[4],wdot=case[5],t_cross=case[6],
                 T_end=case[7],dt=case[8],seed=case[9]['seed'],T_on=case[9].get('T_on',0.))
    late=data['t']>=.9*case[7]
    status={'state':'COMPLETED_NUMERICAL_TRAJECTORY','case_id':c['case_id'],
            'scientific_acceptance':'PENDING_ENERGY_STATIONARITY_AND_MATCHED_COMPARISON_REVIEW',
            't_final':float(data['t'][-1]),'rows':len(data['t']),'resumes':resumes,
            'wall_seconds':previous_wall+time.monotonic()-started,'Q_in':Q,'Ti_over_Te':case[9]['Ti_over_Te'],
            'relative_budget_residual':float(abs(data['budget_err'][-1])/max(abs(Q),1e-30)),
            'late_max_abs_power_over_peak':float(abs(data['P_in'][late]).max()/max(abs(data['P_in']).max(),1e-30)),
            'late_Q_range_over_final_Q':float(np.ptp(data['Q_in'][late])/max(abs(Q),1e-30))}
    status['late_mean_P_in']=float(data['P_in'][data['t']>=.5*case[7]].mean())
    status['late_mean_W0']=float(data['W0'][data['t']>=.5*case[7]].mean())
    (workdir/'status.json').write_text(json.dumps(status,indent=2)+'\n')
    return 0

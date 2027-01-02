"""Run the frozen heated driver with complete diagnostics and exact thermal-cache restarts."""
from pathlib import Path
import sys,json,hashlib,time
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'reference/python'))
from zakharov import savez_atomic
from thermal_restart import operator_state,restore_operators
from ion_stability import theta_limit,ensure_stable_temperature

def namespace(c,gpu,workdir):
    path=HERE/'reference/python/run_zakharov.py'
    source=path.read_text().split('# ---- main loop')[0]
    if c.get('qualification'):
        old='max(1e4, T_end/N_CHUNKS)';assert source.count(old)==1
        source=source.replace(old,'max(200.0, T_end/N_CHUNKS)')
    ns={'__file__':str(path),'__name__':'reference_driver'}
    exec(compile(source,str(path),'exec'),ns)
    ns['RUN_DIR']=Path(workdir)/'native';ns['RUN_DIR'].mkdir(parents=True,exist_ok=True)
    ns['ARCHIVE_DIR']=ns['RUN_DIR'];ns['USE_GPU']=gpu
    if c.get('qualification'):
        ns.update(N_CHUNKS=3,N_SNAPS=6,PROGRESS_EVERY=0,Ws0=1e-3)
    else:
        case=c['reference_case'];original=next(x for x in ns['CASES'] if x[0]=='ZheatD3-twin')
        dt=case[8];seed=case[9].get('seed',0)
        assert (dt,seed) in ((.5,1),(.25,0),(.25,1))
        tag='dt0p5' if dt==.5 else 'dt0p25'
        expected={**original[9],'tag':tag}
        if seed:expected['seed']=seed
        assert case[0]==f'ZheatD3-twin-{tag}-s{seed}' and case[1:8]==list(original[1:8])
        assert case[9]==expected
    case=c['reference_case'];pars={**ns['DEFAULTS'],**case[9]}
    tag=ns['case_tag'](*case[1:6],pars)
    return ns,tag,pars

def execute(c,gpu=True,workdir='.',stop_after_chunks=None):
    workdir=Path(workdir);workdir.mkdir(parents=True,exist_ok=True)
    ns,tag,pars=namespace(c,gpu,workdir)
    checkpoint=workdir/'restart.npz';native=ns['RUN_DIR']
    config=json.dumps(c,sort_keys=True);digest=hashlib.sha256(config.encode()).hexdigest()
    ckpt=native/(tag+'.ckpt.npz');part=native/(tag+'_part.npz')
    previous_wall=0.;resumes=0;start_chunk=0
    if checkpoint.exists():
        with np.load(checkpoint,allow_pickle=False) as z:
            if str(z['config_hash'])!=digest:raise RuntimeError('Restart configuration hash mismatch')
            previous_wall=float(z['wall_seconds']);resumes=int(z['resumes'])+1
            start_chunk=int(z['part_ckpt_chunk'])
            savez_atomic(ckpt,**{k[6:]:z[k] for k in z.files if k.startswith('state_')})
            savez_atomic(part,**{k[5:]:z[k] for k in z.files if k.startswith('part_')})
            print(f'RESUME {c["case_id"]} t={float(z["state_t"])} chunk={start_chunk} caches=exact',flush=True)
    captured={}
    base=ns['HeatedZakharov']
    class CheckpointHeated(base):
        def __init__(self,*args,**kwargs):
            super().__init__(*args,**kwargs);captured['model']=self
            self._ion_theta_limit=theta_limit(self,c['reference_case'][8])
        def _check_ion_step(self):
            ensure_stable_temperature(self,self._ion_theta_limit,c.get('ion_stability_margin',.8))
        def step(self,dt):
            self._check_ion_step()
            super().step(dt)
            self._check_ion_step()
        def load_state(self,path):
            super().load_state(path)
            with np.load(checkpoint,allow_pickle=False) as z:
                assert str(z['config_hash'])==digest and float(z['state_t'])==self.t
                restore_operators(self,z)
    ns['HeatedZakharov']=CheckpointHeated
    started=time.monotonic();original=ns['savez_atomic'];last={}
    def save_part(path,**arrays):
        original(path,**arrays);assert Path(path)==part
        model=captured['model']
        assert all(np.isfinite(arrays[k]).all() for k in model.diag_keys)
        elapsed=previous_wall+time.monotonic()-started
        with np.load(ckpt,allow_pickle=False) as z:
            assert float(z['t'])==float(arrays['ckpt_t'])==model.t
            savez_atomic(checkpoint,config_json=config,config_hash=digest,wall_seconds=elapsed,resumes=resumes,
                **{'state_'+k:z[k] for k in z.files},**{'part_'+k:v for k,v in arrays.items()},
                **{'ops_'+k:v for k,v in operator_state(model).items()})
        last.clear();last.update(arrays)
        if elapsed>c['max_total_wall_seconds']:raise RuntimeError('Compute-time cap reached; state retained')
        if model.t<c['reference_case'][7] and (time.monotonic()-started>=c['checkpoint_wall_seconds'] or
            (stop_after_chunks and int(arrays['ckpt_chunk'])-start_chunk>=stop_after_chunks)):
            raise SystemExit(85)
    ns['savez_atomic']=save_part
    ns['run_case'](*c['reference_case'][1:])
    if not last:
        with np.load(checkpoint,allow_pickle=False) as z:last.update({k[5:]:z[k] for k in z.files if k.startswith('part_')})
    data={k:last[k] for k in base.diag_keys};case=c['reference_case']
    # The committed expression for T_end is 568799.9999999999; integer dt stepping
    # reaches 568800. Preserve that reference behavior and allow only float roundoff.
    assert np.all(np.diff(data['t'])>0) and abs(data['t'][-1]-case[7])<1e-8
    assert all(np.isfinite(x).all() for x in data.values())
    Q=float(data['Q_in'][-1]);Qlin=np.pi*case[4]**2/(2*case[5])
    heat_residual=pars['heat_capacity']*(data['theta']-1)+data['Q_cool']-data['Q_loss']
    savez_atomic(workdir/'result.npz',**data,heat_closure_residual=heat_residual,
        config_json=config,config_hash=digest,Q_lin=Qlin,ndim=case[1],N=case[2],L=case[3],
        E_DP=case[4],wdot=case[5],t_cross=case[6],T_end=case[7],dt=case[8],
        seed=pars['seed'],heat_capacity=pars['heat_capacity'],relax_rate=pars['relax_rate'],
        rel_shift=pars['rel_shift'],theta_tol=pars['theta_tol'])
    late=data['t']>=.9*case[7];loss=max(abs(float(data['Q_loss'][-1])),1e-30)
    status={'state':'COMPLETED_NUMERICAL_TRAJECTORY','case_id':c['case_id'],
        'scientific_acceptance':'PENDING_ENERGY_COMPLETION_AND_CONVERGENCE_REVIEW',
        't_final':float(data['t'][-1]),'rows':len(data['t']),'resumes':resumes,
        'wall_seconds':previous_wall+time.monotonic()-started,'Q_in':Q,'Q_lin':Qlin,'f':Q/Qlin,
        'theta_peak':float(data['theta'].max()),'theta_final':float(data['theta'][-1]),
        'Q_loss':float(data['Q_loss'][-1]),'Q_cool':float(data['Q_cool'][-1]),
        'relative_budget_residual':float(abs(data['budget_err'][-1])/max(abs(Q),1e-30)),
        'heat_closure_absolute':float(heat_residual[-1]),
        'heat_closure_relative_to_final_loss':float(heat_residual[-1]/loss),
        'max_heat_closure_over_final_loss':float(abs(heat_residual).max()/loss),
        'late_max_abs_power_over_peak':float(abs(data['P_in'][late]).max()/max(abs(data['P_in']).max(),1e-30)),
        'late_Q_range_over_final_Q':float(np.ptp(data['Q_in'][late])/max(abs(Q),1e-30)),
        'restart_operator_policy':'Exact saved coefficients, refresh temperature and integrating-factor cache'}
    (workdir/'status.json').write_text(json.dumps(status,indent=2)+'\n')
    return 0

"""Run the frozen L1 driver, adding transactional, cache-preserving scheduler restarts."""
from pathlib import Path
import os,sys,json,hashlib,time,shutil,textwrap
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'reference/python'))
from zakharov import savez_atomic
SCRIPT=HERE/'reference/review/run_self_limited.py'
SETUP='# ---- set up or resume'
ADVANCE='# ---- three-stage advance'
SAVE='# ---- save and report'
OPS=('Gamma_k','lin_E','ion_damp','ion_k2')

def namespace(c,gpu,workdir):
    source=SCRIPT.read_text();prefix,rest=source.split(SETUP,1)
    setup,rest=rest.split(ADVANCE,1);advance,save=rest.split(SAVE,1)
    setup,advance,save=(part.split('\n',1)[1] for part in (setup,advance,save))
    saved=dict(os.environ)
    for key in list(os.environ):
        if key.startswith('SL_'):del os.environ[key]
    os.environ.update(c['env'],SL_GPU='1' if gpu else '0',SL_OUT_DIR=str(Path(workdir)/'native'))
    ns={'__file__':str(SCRIPT),'__name__':'reference_self_limited'}
    try:exec(compile(prefix,str(SCRIPT),'exec'),ns)
    finally:os.environ.clear();os.environ.update(saved)
    if c.get('qualification'):
        # These explicit short-test overrides never occur in production configurations.
        if c.get('short_test_overrides',True):ns['Ws0']=1e-3;ns['HEAT_CAPACITY']=.05
        if c.get('test_end')=='reached':ns['X_END2']=ns['X_SW']
    else:
        assert not any(k in c['env'] for k in ('SL_WDOT_FAST','SL_T_STALL','SL_T_SMOOTH','SL_T_CHUNK','SL_T_CKPT','SL_T2_MAX'))
        assert ns['DT'] in (.25,.5) and ns['A_EFF']==3.3 and ns['DTHETA']==.03
        assert ns['SEED'] in (2,3)
        assert ns['N']==256 and ns['L']==512. and ns['X_SW']==-.3
    return ns,(setup,advance,save)

def operator_state(model):
    d={'theta_ops':model._theta_ops,'if_dt':np.nan if model._if_dt is None else model._if_dt}
    for key in OPS:d[key]=model._to_host(getattr(model,key))
    if model._if_dt is not None:
        for key in ('_eh','_e1'):d[key]=model._to_host(getattr(model,key))
    return d

def restore_operators(model,z):
    # Do not re-evaluate coefficients: retain the exact arrays, including the initial
    # host-generated operators and the last refresh temperature/integrating factors.
    model._theta_ops=float(z['ops_theta_ops'])
    model._if_dt=None if np.isnan(z['ops_if_dt']) else float(z['ops_if_dt'])
    for key in OPS:setattr(model,key,model.xp.asarray(z['ops_'+key]))
    if model._if_dt is not None:
        for key in ('_eh','_e1'):setattr(model,key,model.xp.asarray(z['ops_'+key]))

def reference(c,gpu,workdir):
    ns,parts=namespace(c,gpu,workdir)
    for part in parts:exec(compile(part,str(SCRIPT),'exec'),ns)
    ns['model'].save_state(Path(workdir)/'final.ckpt.npz')
    return ns

def execute(c,gpu=True,workdir='.',stop_rule=None):
    workdir=Path(workdir);workdir.mkdir(parents=True,exist_ok=True)
    ns,(setup,advance,save)=namespace(c,gpu,workdir)
    ns['OUT_DIR'].mkdir(parents=True,exist_ok=True)
    config=json.dumps(c,sort_keys=True);digest=hashlib.sha256(config.encode()).hexdigest()
    restart=workdir/'restart.npz';wall=0.;resumes=0;before_advance=False
    if restart.exists():
        with np.load(restart,allow_pickle=False) as z:
            if str(z['config_hash'])!=digest:raise RuntimeError('Restart configuration hash mismatch')
            wall=float(z['wall_seconds']);resumes=int(z['resumes'])+1
            before_advance=bool(z['resume_before_advance'])
            savez_atomic(ns['CKPT'],**{k[6:]:z[k] for k in z.files if k.startswith('state_')})
            savez_atomic(ns['PART'],**{k[5:]:z[k] for k in z.files if k.startswith('part_')})
    exec(compile(setup,str(SCRIPT),'exec'),ns)
    if restart.exists():
        with np.load(restart,allow_pickle=False) as z:restore_operators(ns['model'],z)
        print(f'RESUME {c["case_id"]} stage={ns["stage"]} t={ns["model"].t} caches=exact',flush=True)
    started=time.monotonic();original=ns['write_checkpoint'];finishing=False
    def checkpoint():
        original()
        model=ns['model'];elapsed=wall+time.monotonic()-started
        diag=ns['diag'];assert all(np.isfinite(diag[k]).all() for k in model.diag_keys)
        with np.load(ns['CKPT']) as state,np.load(ns['PART']) as part:
            assert float(state['t'])==float(part['ckpt_t'])
            at_switch=bool(ns.get('switched',False) and
                ((ns['stage']==2 and model.t==ns['T1']) or (ns['stage']==3 and model.t==model.t2)))
            savez_atomic(restart,config_json=config,config_hash=digest,wall_seconds=elapsed,resumes=resumes,
                resume_before_advance=at_switch,
                **{'state_'+k:state[k] for k in state.files},
                **{'part_'+k:part[k] for k in part.files},
                **{'ops_'+k:v for k,v in operator_state(model).items()})
        if not finishing:
            if elapsed>c['max_total_wall_seconds']:raise RuntimeError('Compute-time cap reached; state retained')
            forced=(stop_rule=='switch' and ns['stage']==2) or (stop_rule=='inside_stage2' and ns['stage']==2 and model.t>ns['T1']) or (stop_rule=='second_switch' and ns['stage']==3)
            if forced or time.monotonic()-started>=c['checkpoint_wall_seconds']:raise SystemExit(85)
    ns['write_checkpoint']=checkpoint
    if before_advance:
        # A switch checkpoint occurs inside a loop iteration, before its mandatory
        # advance. Complete that original block before reconsidering stage decisions.
        ns['switched']=True
        tail=textwrap.dedent(advance.split('    # --- advance one chunk ---\n',1)[1])
        exec(compile(tail,str(SCRIPT),'exec'),ns)
    exec(compile(advance,str(SCRIPT),'exec'),ns)
    finishing=True;checkpoint()
    shutil.copyfile(ns['CKPT'],workdir/'final.ckpt.npz')
    exec(compile(save,str(SCRIPT),'exec'),ns)
    shutil.copyfile(ns['OUT'],workdir/'result.npz')
    out=ns['out'];t=out['t'];assert np.all(np.diff(t)>0) and t[-1]==ns['model'].t
    sw=np.flatnonzero(t==ns['T1']);assert len(sw)==1
    Q=float(out['Q_in'][-1]);qloss=float(out['Q_loss'][-1]);C=ns['HEAT_CAPACITY']
    closure=C*(float(out['theta'][-1])-1)+float(out['Q_cool'][-1])-qloss
    late=t>=t[0]+.9*(t[-1]-t[0])
    turbulent=bool(out['Ws'][sw[0]]>ns['WS_LIT']);end=ns['stage2_end']
    status={'state':'COMPLETED_NUMERICAL_TRAJECTORY','case_id':c['case_id'],
        'scientific_acceptance':'FAILED_PREPARATION_OR_STAGE2_END' if not turbulent or end in ('quiet','cap') else 'PENDING_ENERGY_COMPLETION_CONVERGENCE_REVIEW',
        't_final':float(t[-1]),'rows':len(t),'resumes':resumes,'wall_seconds':wall+time.monotonic()-started,
        't_sw1':ns['T1'],'t_sw2':ns['model'].t2,'stage2_end':end,'Ws_switch':float(out['Ws'][sw[0]]),'turbulent_at_switch':turbulent,
        'c_core':ns['c_core'],'c_wing':ns['c_wing'],'c_total':ns['c_core']+ns['c_wing'],'Q_in':Q,'Q_loss':qloss,
        'relative_budget_residual':float(abs(out['budget_err'][-1])/max(abs(Q),1e-30)),
        'heat_closure_absolute':closure,'heat_closure_relative_to_loss':closure/max(abs(qloss),1e-30),
        'late_max_abs_power_over_peak':float(abs(out['P_in'][late]).max()/max(abs(out['P_in']).max(),1e-30)),
        'late_Q_range_over_final_Q':float(np.ptp(out['Q_in'][late])/max(abs(Q),1e-30)),
        'restart_operator_policy':'Exact saved coefficient arrays and integrating-factor cache'}
    (workdir/'status.json').write_text(json.dumps(status,indent=2)+'\n')
    return ns

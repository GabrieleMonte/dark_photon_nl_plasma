"""Frozen PIC driver with atomic state/history checkpoints and preserved deposited grids."""
from pathlib import Path
import sys,json,hashlib,time
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'reference/python'))
from espic import DIAG_KEYS
import restart_io

def namespace(c,workdir):
    path=HERE/'reference/python/run_espic.py';source=path.read_text().split('# ---- main loop')[0]
    ns={'__file__':str(path),'__name__':'reference_pic_driver'}
    exec(compile(source,str(path),'exec'),ns)
    ns['RUN_DIR']=Path(workdir)/'native';ns['RUN_DIR'].mkdir(parents=True,exist_ok=True)
    ns['ARCHIVE_DIR']=ns['RUN_DIR']
    if c.get('qualification'):ns.update(N_CHUNKS=3,N_SNAPS=3,PROGRESS_EVERY=1000000)
    else:
        assert c['reference_case'] in [list(x) for x in ns['CASES']]
        assert c['reference_case'][0] in ('P1-s1','P1-s2','H3-s1')
    case=c['reference_case'];pars={**ns['DEFAULTS'],**case[6]};tag=ns['case_tag'](case[1],case[2],case[5],pars)
    return ns,tag,pars

def audit_restore(pic,z,cp):
    checks={}
    for name,s in pic.sp.items():
        for key in ('x','y','vx','vy'):
            checks[name+'_'+key]=bool(np.array_equal(cp.asnumpy(s[key]),z['state_'+name+'_'+key]))
        checks[name+'_dens']=bool(np.array_equal(cp.asnumpy(s['dens']),z['cache_'+name+'_dens']))
        checks[name+'_u']=bool(np.array_equal(pic.u_mean[name],z['state_'+name+'_u']))
    for key in ('t','step_count','E0','Q_in','Q_ref','Q_cool','Q_cool_ref','K_th_target','E_tot0','N','Ny'):
        checks[key]=bool(np.array_equal(np.asarray(getattr(pic,key)),z['state_'+key],equal_nan=True))
    acc=[pic.Q_grid,pic.Q_grid_ref,pic.Q_cool_res_ref,pic.U_int0,pic.E_part0]
    checks['energy_acc']=bool(np.array_equal(acc,z['state_energy_acc'],equal_nan=True))
    checks['poisson_filter']=pic.poisson_filter==str(z['state_poisson_filter'])
    assert all(checks.values()),checks
    return checks

def execute(c,workdir='.',stop_after_chunks=None):
    workdir=Path(workdir);workdir.mkdir(parents=True,exist_ok=True)
    ns,tag,pars=namespace(c,workdir);cp=ns['cp'];native=ns['RUN_DIR']
    ckpt=native/(tag+'.ckpt.npz');part=native/(tag+'_part.npz');restart=workdir/'restart.npz'
    config=json.dumps(c,sort_keys=True);digest=hashlib.sha256(config.encode()).hexdigest()
    previous_wall=0.;resumes=0;start_chunk=0
    if restart.exists():
        with np.load(restart,allow_pickle=False) as z:
            if str(z['config_hash'])!=digest:raise RuntimeError('Restart configuration hash mismatch')
            previous_wall=float(z['wall_seconds']);resumes=int(z['resumes'])+1;start_chunk=int(z['part_ckpt_chunk'])
        restart_io.restore_pair(restart,ckpt,part)
    captured={};base=ns['ESPIC2D']
    class RestartPIC(base):
        def __init__(self,*args,**kwargs):
            super().__init__(*args,**kwargs);captured['pic']=self
        def _load(self):
            if not restart.exists():return super()._load()
            # The driver immediately calls load_state. Avoid allocating a fresh
            # 134-million-particle realization just to replace it with the checkpoint.
            self.sp={'e':{'q':-1.,'m':1.},'i':{'q':1.,'m':self.m_i}};self.u_mean={}
        def _deposit(self,x,y):
            if hasattr(self,'_restoring_dens'):return cp.asarray(next(self._restoring_dens))
            return super()._deposit(x,y)
        def load_state(self,path):
            with np.load(restart,allow_pickle=False) as z:
                self._restoring_dens=iter([z['cache_e_dens'],z['cache_i_dens']])
                try:super().load_state(path)
                finally:del self._restoring_dens
                checks=audit_restore(self,z,cp)
            audit={'passed':True,'checks':checks,'step_count':self.step_count,'resumes':resumes}
            (workdir/'restore_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
            print(f'RESUME {c["case_id"]} step={self.step_count} grids=preserved audit=passed',flush=True)
    ns['ESPIC2D']=RestartPIC
    started=time.monotonic();original=ns['savez_atomic'];last={};final_state={}
    def save_part(path,**arrays):
        original(path,**arrays);assert Path(path)==part;pic=captured['pic']
        assert all(np.isfinite(arrays[k]).all() for k in DIAG_KEYS)
        elapsed=previous_wall+time.monotonic()-started
        with np.load(ckpt,allow_pickle=False) as z:assert float(z['t'])==float(arrays['ckpt_t'])==pic.t
        restart_io.pack(restart,ckpt,part,dict(config_json=config,config_hash=digest,wall_seconds=elapsed,resumes=resumes,
            cache_e_dens=cp.asnumpy(pic.sp['e']['dens']),cache_i_dens=cp.asnumpy(pic.sp['i']['dens'])))
        last.clear();last.update(arrays);final_state.update(t=pic.t,step_count=pic.step_count)
        if elapsed>c['max_total_wall_seconds']:raise RuntimeError('Compute-time cap reached; state retained')
        n_total=int(round(c['reference_case'][4]/pars['dt']))
        if pic.step_count<n_total and (time.monotonic()-started>=c['checkpoint_wall_seconds'] or
            (stop_after_chunks and int(arrays['ckpt_chunk'])-start_chunk>=stop_after_chunks)):
            raise SystemExit(85)
    ns['savez_atomic']=save_part
    ns['run_case'](*c['reference_case'][1:])
    if not last:
        with np.load(restart,allow_pickle=False) as z:
            last.update({k[5:]:z[k] for k in z.files if k.startswith('part_')})
            final_state.update(t=float(z['state_t']),step_count=int(z['state_step_count']))
    data={k:last[k] for k in DIAG_KEYS};case=c['reference_case'];dt=pars['dt'];n_total=int(round(case[4]/dt))
    diag_every=max(ns['DIAG_EVERY'],n_total//ns['N_DIAG_MAX'])
    expected_times=np.arange(0,n_total,diag_every)*dt
    clock_tol=max(1e-8,5e-10*max(1.,case[4]))
    assert final_state['step_count']==n_total and abs(final_state['t']-n_total*dt)<clock_tol
    assert len(data['t'])==len(expected_times) and np.all(np.diff(data['t'])>0)
    assert np.allclose(data['t'],expected_times,rtol=0,atol=clock_tol)
    Q=float(data['Q_in'][-1]);Qlin=np.pi*case[1]**2/(2*case[2]);scale=max(abs(Q),1e-30)
    split=data['budget_err']-data['budget_res']-data['Q_num']-((data['U_grid']-data['U_grid'][0])-(data['U_int']-data['U_int'][0]))
    assert case[5]==0 # Thermostat centering adds a term for cooled runs; these are uncooled.
    np.savez(workdir/'result.npz',**data,config_json=config,config_hash=digest,Q_lin=Qlin,
        state_t=final_state['t'],step_count=n_total,dt=dt,diag_every=diag_every,
        E_DP=case[1],wdot=case[2],t_cross=case[3],T_end=case[4],L=pars['L'],ppc=pars['ppc'],seed=pars['seed'])
    late=data['t']>=.9*case[4]
    status={'state':'COMPLETED_NUMERICAL_TRAJECTORY','case_id':c['case_id'],
        'scientific_acceptance':'PENDING_ENERGY_NUMERICAL_HEATING_COMPLETION_AND_SEED_REVIEW',
        'state_t':final_state['t'],'step_count':n_total,'last_diagnostic_t':float(data['t'][-1]),
        'rows':len(data['t']),'diag_every':diag_every,'resumes':resumes,
        'wall_seconds':previous_wall+time.monotonic()-started,'Q_in':Q,'Q_lin':Qlin,'f':Q/Qlin,
        'old_budget_over_abs_Q':float(data['budget_err'][-1]/scale),
        'numerical_heating_over_abs_Q':float(data['Q_num'][-1]/scale),
        'new_budget_res_over_abs_Q':float(data['budget_res'][-1]/scale),
        'max_new_budget_res_over_abs_Q':float(abs(data['budget_res']).max()/scale),
        'heuristic_centered_max_over_abs_Q':float(abs(data['budget_res']+.5*dt**2*data['U_grid']).max()/scale),
        'max_energy_decomposition_defect':float(abs(split).max()),
        'late_max_abs_power_over_peak':float(abs(data['P_in'][late]).max()/max(abs(data['P_in']).max(),1e-30)),
        'late_Q_range_over_final_Q':float(np.ptp(data['Q_in'][late])/scale)}
    (workdir/'status.json').write_text(json.dumps(status,indent=2)+'\n')
    return 0

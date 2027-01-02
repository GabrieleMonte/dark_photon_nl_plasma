"""Checkpoint/diagnostic adapter around pinned upstream B drivers; solver is unchanged."""
from pathlib import Path
import argparse, hashlib, json, os, sys, time
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'reference/python'))
from zakharov import DrivenZakharov, savez_atomic


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(4*1024**2), b''):
            h.update(block)
    return h.hexdigest()


def reference_namespace(c, gpu=True):
    """Execute only reference definitions, never its production loop."""
    family = c['family']
    rel = 'run_ramp_hold.py' if family == 'B1' else 'run_offresonance_long.py'
    path = HERE / 'reference/review' / rel
    text = path.read_text().split('# ---- run')[0]
    env = {'RH_NDIM': '3', 'RH_X': str(c['x']), 'RH_T': str(c['hold_time']),
           'RH_L': str(c['L']), 'RH_SEED': str(c['seed']),
           'LONG_NDIM': '3', 'LONG_BRANCH': 'hot', 'LONG_X': str(c['x']),
           'LONG_T': str(c['hold_time'])}
    saved = {k: os.environ.get(k) for k in env}
    try:
        os.environ.update(env)
        ns = {'__file__': str(path), '__name__': 'reference_definitions'}
        exec(compile(text, str(path), 'exec'), ns)
    finally:
        for k, v in saved.items():
            if v is None: os.environ.pop(k, None)
            else: os.environ[k] = v
    for key, value in [('E_DP', c['E_DP']), ('ZETA_REF', c['zeta_ref']), ('DT', c['dt'])]:
        if key=='DT' and c.get('numerical_refinement'):
            assert ns[key] in (1.,2.) and value==1., 'Only the documented dt=1 refinement is allowed'
            ns[key]=value
        else:assert ns[key] == value, (key, ns[key], value)
    if family == 'B1':
        assert ns['N'] == c['N'] and ns['SEED'] == c['seed']
        model = ns['TwoStageHoldZakharov'](3, c['N'], c['L'], c['E_DP'],
            mu=ns['me_over_mp'], Ti_over_Te=1.0, Gamma_c=ns['Gamma_c_RN'],
            k_c=ns['k_c_RN'], nu_s=ns['nu_s_def'], use_gpu=gpu)
        end = ns['T_RAMP'] + c['hold_time']
    else:
        model = DrivenZakharov(3, c['N'], c['L'], c['E_DP'],
            mu=ns['me_over_mp'], Ti_over_Te=1.0, Gamma_c=ns['Gamma_c_RN'],
            k_c=ns['k_c_RN'], nu_s=ns['nu_s_def'],
            Delta0=c['x']*c['zeta_ref'], wdot=0.0, t_cross=0.0, use_gpu=gpu)
        end = c['hold_time']
    if gpu and model.xp is np:
        raise RuntimeError('GPU required; refusing NumPy fallback')
    return model, ns, end


def mode_energies(model, ns, family):
    return ns['mode_pair_energies'](model) if family == 'B1' else []


def execute(c, initial=None, gpu=True, stop_after_chunks=None, workdir='.'):
    workdir = Path(workdir); workdir.mkdir(parents=True, exist_ok=True)
    checkpoint = workdir/'restart.npz'
    config_json = json.dumps(c, sort_keys=True)
    config_hash = hashlib.sha256(config_json.encode()).hexdigest()
    m, ns, end = reference_namespace(c, gpu)
    keys = m.diag_keys
    history = {k: [] for k in keys}; tm = []; wm = []
    start_chunk = 0; wall_previous = 0.0; resumes = 0
    if checkpoint.exists():
        with np.load(checkpoint, allow_pickle=False) as z:
            if str(z['config_hash']) != config_hash:
                raise RuntimeError('Restart configuration hash mismatch')
            for k in keys: history[k] = list(z['diag_'+k])
            tm = list(z['t_mode']); wm = list(z['W_mode'])
            start_chunk = int(z['next_chunk']); wall_previous = float(z['wall_seconds'])
            baseline = json.loads(str(z['initial_ledger'])); resumes = int(z['resumes']) + 1
        m.load_state(checkpoint)
        if history['t'] and m.t != history['t'][-1]:
            raise RuntimeError('Single-file restart state/history time mismatch')
        print(f'RESUME {c["case_id"]} t={m.t} next_chunk={start_chunk}', flush=True)
    else:
        if c['family'] == 'B2':
            if initial is None: raise ValueError('B2 requires a hot checkpoint')
            if c.get('checkpoint_sha256') and digest(initial) != c['checkpoint_sha256']:
                raise RuntimeError('Initial checkpoint SHA mismatch')
            m.load_state(initial)
            m.t = 0.0  # exactly upstream: preserve fields and inherited energy counters
        else:
            m.seed_noise(c['noise_Ws'], seed=c['seed'])
        W0, Ws, _, _ = m.mode_energies()
        baseline = {'W': W0+Ws, 'Q_in': m.Q_in, 'Q_loss': m.Q_loss}
        if c['family'] == 'B1': tm=[m.t]; wm=[mode_energies(m, ns, 'B1')]
    wall_start = time.monotonic()

    def save(next_chunk):
        # One atomically replaced NPZ includes both state and complete diagnostic history.
        savez_atomic(checkpoint, E_hat=m._to_host(m.E_hat), nu_hat=m._to_host(m.nu_hat),
            u_hat=m._to_host(m.u_hat), t=m.t, Q_in=m.Q_in, Q_loss=m.Q_loss,
            W_start=m.W_start, config_json=config_json, config_hash=config_hash,
            next_chunk=next_chunk, wall_seconds=wall_previous+time.monotonic()-wall_start,
            initial_ledger=json.dumps(baseline), resumes=resumes,
            t_mode=np.asarray(tm), W_mode=np.asarray(wm),
            **{'diag_'+k: np.asarray(v) for k,v in history.items()})

    steps = c['chunk_steps']; dt = c['dt']; chunks = int(np.ceil(end/(steps*dt)))
    for i in range(start_chunk, chunks):
        target = min((i+1)*steps*dt, end)
        if target > m.t:
            out = m.run(target, dt, diag_every=c['diag_every'])
            for k in keys: history[k].extend(out[k])
            if not all(np.isfinite(np.asarray(history[k][-len(out[k]):])).all() for k in keys):
                raise FloatingPointError('Non-finite diagnostic series')
            if c['family'] == 'B1':
                tm.append(m.t); wm.append(mode_energies(m, ns, 'B1'))
        elapsed = time.monotonic()-wall_start
        if i % 5 == 0:
            print(f'{c["case_id"]} chunk={i+1}/{chunks} t={m.t:g} Qin={m.Q_in:.9g} elapsed={elapsed:.1f}s',flush=True)
        if wall_previous + elapsed > c['max_total_wall_seconds']:
            save(i+1)
            raise RuntimeError('Registered total compute-time cap reached; retained state')
        if i+1 < chunks and (elapsed >= c['checkpoint_wall_seconds'] or
                            (stop_after_chunks and i-start_chunk+1 >= stop_after_chunks)):
            save(i+1)
            return 85
    save(chunks)
    data = {k: np.asarray(v) for k,v in history.items()}
    assert np.all(np.diff(data['t']) > 0)
    assert abs(m.t-round(end/dt)*dt) < 1e-7
    local_q = data['Q_in']-baseline['Q_in']; local_loss=data['Q_loss']-baseline['Q_loss']
    local_residual=data['W0']+data['Ws']-baseline['W']-local_q+local_loss
    extra = dict(config_json=config_json, config_hash=config_hash,
                 Q_in_local=local_q, Q_loss_local=local_loss, budget_err_local=local_residual,
                 zeta_ref=c['zeta_ref'], E_DP=c['E_DP'], N=c['N'], L=c['L'], seed=c['seed'])
    if c['family']=='B1':
        extra.update(x_hold=c['x'], t_ramp=ns['T_RAMP'], t_fast=ns['T_FAST'],
                     wdot_fast=ns['WDOT_FAST'], wdot_slow=ns['WDOT_SLOW'],
                     t_mode=np.asarray(tm), W_mode=np.asarray(wm))
    else:
        edges=np.linspace(0,end,int(round(end/ns['T_BLOCK']))+1)
        means=np.array([data['P_in'][(data['t']>a)&(data['t']<=b)].mean() for a,b in zip(edges[:-1],edges[1:])])
        extra.update(branch='hot', x=c['x'], block_edges=edges, P_blocks=means)
    savez_atomic(workdir/'result.npz', **data, **extra)
    status={'state':'COMPLETED_NUMERICAL_TRAJECTORY','case_id':c['case_id'],
            'scientific_acceptance':'PENDING_STATIONARITY_AND_UNCERTAINTY_REVIEW',
            't_final':m.t,'rows':len(data['t']),'resumes':resumes,
            'wall_seconds':wall_previous+time.monotonic()-wall_start,
            'Q_in_local':float(local_q[-1]),'Q_loss_local':float(local_loss[-1]),
            'budget_err_local':float(local_residual[-1]),
            'budget_relative_to_local_work':float(abs(local_residual[-1])/max(abs(local_q[-1]),1e-30))}
    (workdir/'status.json').write_text(json.dumps(status,indent=2)+'\n')
    return 0


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('config');p.add_argument('--initial');p.add_argument('--cpu',action='store_true')
    a=p.parse_args()
    sys.exit(execute(json.loads(Path(a.config).read_text()),a.initial,gpu=not a.cpu))

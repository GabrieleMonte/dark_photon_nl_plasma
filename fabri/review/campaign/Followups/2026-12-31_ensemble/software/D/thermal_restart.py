"""Exact thermal-cache restart helpers, reused from the qualified L1 CPU adapter."""
import numpy as np
OPS=('Gamma_k','lin_E','ion_damp','ion_k2')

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

import numpy as np
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/fdist/'
for lab in ('P1-age', 'H3', 'H3-cool'):
    z = np.load(R + f'fdist_{lab}.npz', allow_pickle=True)
    e, h = z['e_speed_edges'], z['e_speed_hist'].astype(float)
    n_below = float(z['e_speed_n_below']); N = float(z['n_part'])
    c = np.sqrt(e[:-1]*e[1:])          # log-spaced?
    lin = np.allclose(np.diff(e), np.diff(e)[0])
    cen = 0.5*(e[:-1] + e[1:]) if lin else c
    en = h*cen**2
    tot_n = h.sum() + n_below
    sc = float(z['e_sigma_core'])
    print(f'{lab}: speed bins {"linear" if lin else "log"}; sum hist + below = {tot_n:.0f} vs n_part {N:.0f}; '
          f'<v^2> from hist = {en.sum()/N:.4f} (2 T/T0 = {2*float(z["e_T_over_T0"]):.4f})')
    for cut in (3, 5, 10):
        m = cen > cut*sc
        print(f'   |v| > {cut} sigma_core = {cut*sc:.2f} v_th: number {h[m].sum()/N:.4%}  energy {en[m].sum()/en.sum():.3%}')
    for vabs in (4, 6.4, 10, 20, 40, 57.6):
        m = cen > vabs
        print(f'   |v| > {vabs:5.1f} v_th0: number {h[m].sum()/N:.3e} (count {h[m].sum():.0f})  energy share {en[m].sum()/en.sum():.3%}  '
              f'energy [W_*] {en[m].sum()/N:.4f}')
    # 1D component hist: core temperature from |vx| median
    ve, hx, hy = z['e_v_edges'], z['e_vx_hist'].astype(float), z['e_vy_hist'].astype(float)
    vc = 0.5*(ve[:-1] + ve[1:])
    for nm, hh in (('vx', hx), ('vy', hy)):
        cdf = np.cumsum(hh)/hh.sum()
        q25, q75 = np.interp([0.25, 0.75], cdf, ve[1:])
        print(f'   {nm}: sigma_core(IQR) = {(q75-q25)/1.349:.4f}, var = {np.sum(hh*vc**2)/hh.sum():.4f}')
    print(f'   v_max = {float(z["e_v_max"]):.1f}; box phase-velocity limits: (1,0) {512/(2*np.pi):.1f}, (1,1) {512/(2*np.pi)/np.sqrt(2):.1f}, (2,0) {512/(4*np.pi):.1f}')
    print(f'   v_max*dt/dx = {float(z["e_v_max"])*0.1:.1f} cells per step; mean vy = {z["e_mean_xy"][1]:.4f} vs noise {1/np.sqrt(N):.1e}')

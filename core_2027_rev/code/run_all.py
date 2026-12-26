#!/usr/bin/env python3
"""Recompute every number and every plotted curve of the revised Core.
    python run_all.py [section ...] [--sparc DIR]
Sections run in separate processes. Output: results/*.json and ../manuscript/figdata/*."""
import json, os, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
FIG = os.path.join(HERE, '..', 'manuscript', 'figdata'); RES = os.path.join(HERE, 'results')
os.makedirs(FIG, exist_ok=True); os.makedirs(RES, exist_ok=True)


def dat(name, cols, *arrs, fmt='%.5g'):
    np.savetxt(os.path.join(FIG, name), np.column_stack(arrs), fmt=fmt, header=cols, comments='')


def contours(name, X, Y, Z, levels, tol=0.012):
    """Level curves as blank-line separated polylines (vector, simplified)."""
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    from matplotlib.path import Path
    cs = plt.contour(X, Y, Z, levels=levels); out = ['x y']
    dx = tol*(X.max()-X.min())
    for level in cs.allsegs:
        for seg in level:
            if len(seg) < 3: continue
            keep = [seg[0]]
            for q in seg[1:]:
                if np.hypot(*(q-keep[-1])) > dx: keep.append(q)
            keep.append(seg[-1])
            if len(keep) > 2: out += ['%.4g %.4g' % tuple(k) for k in keep] + ['']
    open(os.path.join(FIG, name), 'w').write('\n'.join(out)+'\n')


# =================================================================== sections
def engine():
    from awut import engine as e; r = {}
    rows = []
    for g in (3, .4, .025):
        for dl in (0, .3):
            t, y = e.run_closed([1, 0, 0, 0, .6, .5], g, dl, 2., 12); _, p = e.run_probe([1, 0, 0, 0, .6, .5], dl, 2., 12)
            E = np.array([e.closed_energy(y[:6, i], g) for i in range(len(t))])
            rows.append(dict(g=g, detuning=dl, energy_work_heat=float(np.abs(E+y[6]-y[7]-E[0]).max()),
                             ledger=float(np.abs((y[:4]**2).sum(0)-1).max()),
                             dR_vs_M1M4=float(np.abs((y[:2]**2).sum(0)-(p[:2]**2).sum(0)).max()),
                             dtheta=float(np.abs(y[4]-p[4]).max()), dw=float(np.abs(y[5]-p[5]).max())))
    r['aligned_branch'] = rows
    g = 1.; t, y = e.run_closed([1, 0, 0, 0, 1.6, .25], g, 0, 2., 14, n=141)
    E = np.array([e.closed_energy(y[:6, i], g) for i in range(len(t))])
    dat('closure.dat', 't R O Ediff heat p w', t, (y[:2]**2).sum(0), (y[2:4]**2).sum(0), E-E[0], y[6], np.sin(y[4]/2)**2, y[5])
    # circulating branch
    offs = []
    for ang in (0., .3, .8, 1.2):
        s0 = [np.sqrt(.9), 0, np.sqrt(.1)*np.cos(ang), np.sqrt(.1)*np.sin(ang), .6, .7]
        t, y = e.run_closed(s0, 3., 0, 2., 16, n=241); x = np.hypot(y[0], y[1]); eps = x*(y[0]*y[3]-y[1]*y[2])
        roots = np.sort(np.roots([-1, 1, 0, -eps[0]**2]).real)
        dat(f'circ_{int(ang*10):02d}.dat', 't R', t, x**2)
        offs.append(dict(angle=ang, eps=float(eps[0]), drift=float(np.ptp(eps)), Rmin=float((x**2).min()), Rmin_theory=float(roots[1]), Rmax_theory=float(roots[2])))
    r['circulating_branch'] = offs
    # lock landscape: contours + trajectories
    th = np.linspace(-np.pi, np.pi, 361); w = np.linspace(.004, 1.15, 231); T, W = np.meshgrid(th, w)
    contours('lock_contours.dat', T/np.pi, W, e.lock_potential(T, W), np.r_[np.linspace(-1.3, .1, 15), .2, .4])
    from scipy.integrate import solve_ivp
    for i, s in enumerate([(-2.9, .1), (-2.2, 1.05), (2.95, .9), (2.3, .06), (1.2, 1.1), (-.9, .08)]):
        S = solve_ivp(e.lock_rhs, (0, 14), s, args=(0., 1., 2.), rtol=1e-9, t_eval=np.linspace(0, 14, 90))
        dat(f'lock_traj{i}.dat', 'x w', S.y[0]/np.pi, S.y[1])
    p = np.linspace(0, 1, 101); dat('fold.dat', 'p delta', p, 2*np.sqrt(p)*(1-p))
    u = np.linspace(0, 4, 81); dat('ringdown.dat', 'u R O', u, e.R_ringdown(u), 1-e.R_ringdown(u))
    X = np.logspace(-2, 2, 81); R = e.R_star(X); dat('rstar.dat', 'X R S', X, R, 2*(1-R)/(2-R))
    rng = np.random.default_rng(1); m = 0
    for _ in range(300):
        s = rng.dirichlet([1, 1, 1]); Is, Ib, us, ub = e.ledger_shares(s)
        m = max(m, abs(Is/np.cosh(us)**2-s[0]), abs(Ib/np.cosh(ub)**2-s[1]), abs(1-s[0]-s[1]-(Is*np.tanh(us)**2+Ib*np.tanh(ub)**2)))
    r['census_onto_max_residual'] = float(m)
    # M1: disjoint budgets need no constraint force; a general load does
    worst = 0
    for _ in range(2000):
        n = rng.integers(1, 9); b = rng.dirichlet(np.ones(n+1)); worst = max(worst, b[0]+np.sum(b[1:]*rng.random(n)*rng.random(n)))
    r['M1_disjoint_budget_max_load'] = float(worst)
    return r


def host():
    from awut import host as h; r = {}
    rng = np.random.default_rng(7); m = 0
    for _ in range(500):
        A = rng.normal(size=(3, 3))*.3; ga = np.eye(3)+A@A.T; N = rng.uniform(.3, 2); b = rng.normal(size=3)*.3
        g = np.zeros((4, 4)); g[1:, 1:] = ga; g[0, 1:] = g[1:, 0] = ga@b; g[0, 0] = -N*N+b@ga@b
        m = max(m, np.abs(h.metric_from_host(h.host_from_metric(g))-g).max())
    r['host_tensor_roundtrip_max'] = float(m)
    ratios = np.logspace(0, 2, 17); n = 256; i = np.arange(n)//(n//4); board = (i[:, None]+i[None]) % 2 == 0; eff = []; row = []
    for q in ratios:
        c = np.where(board, 1., q); K = h.effective_stiffness_2d(c, c); eff.append((K[0, 0]+K[1, 1])/2)
    def cell(m):
        i = np.arange(m)//(m//4); c = np.where((i[:, None]+i[None]) % 2 == 0, 1., 9.); return float(np.linalg.eigvalsh(h.effective_stiffness_2d(c, c)).mean())
    row = [(m, cell(m)) for m in (16, 32, 64, 128, 256)]
    dat('homog.dat', 'q harm eff geo arith', ratios, 2*ratios/(1+ratios), eff, np.sqrt(ratios), (1+ratios)/2)
    r['checkerboard_q9'] = [dict(n=a, eff=b, error=abs(b-3)/3) for a, b in row]
    a = np.linspace(.01, 6, 120); dat('symbol.dat', 'ka ratio leading', a, h.isotropic_symbol(a, 1.)/a**2, 1-a**2/20)
    return r


def body():
    from awut import body as b; r = {'omega_min': float(b.omega_min())}
    oms = [.70, .71, .73, .75, .775, .8, .825, .85, .875, .9, .92, .94, .955, .97, .98]; o = [b.observables(w)[0] for w in oms]
    dat('body_scan.dat', 'omega E Q ratio cad grad', oms, [x['E'] for x in o], [x['Q'] for x in o], [x['E']/x['Q'] for x in o],
        [x['inertia_cadence']/x['E'] for x in o], [x['inertia_gradient']/x['E'] for x in o])
    r['virial_max_relative'] = float(max(abs(x['stress_trace'])/x['E'] for x in o))
    r['inertia_vs_energy_max_relative'] = float(max(abs(x['inertia']/x['E']-1) for x in o))
    r['reference'] = {k: float(v) for k, v in b.observables(.75)[0].items()}
    _, (R, f, fp) = b.observables(.75); m = np.searchsorted(R, np.linspace(1e-3, 14, 121))
    s = f*f; dat('body_profile.dat', 'r f cad grad pot', R[m], f[m], .75**2*s[m], fp[m]**2, b.U(s[m]))
    for nm, kw in dict(q=dict(amp=1.05), lump=dict(real_static=True)).items():
        t, c = b.evolve_radial(R, f, .75, T=90, **kw); k = slice(None, None, max(1, len(t)//240)); dat(f'body_evo_{nm}.dat', 't core', t[k], c[k])
        r[f'evolution_{nm}'] = dict(min=float(c.min()), max=float(c.max()), end=float(c[-1]), T=float(t[-1]))
    return r


def weak():
    from awut import gravity as g; from scipy.special import erf; r = {}
    G = g.G; rows = []
    for n in (16, 32, 64, 96, 128):
        dx = 8./n; ax = (np.arange(n)-n/2+.5)*dx; X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij'); q = np.sqrt(X*X+Y*Y+Z*Z)
        s = .6; w = g.WeakField(1e3*np.exp(-q**2/2/s**2)/(2*np.pi*s*s)**1.5, dx); ex = -G*1e3*erf(q/np.sqrt(2)/s)/q
        a = w.acceleration()[0]; am = -G*1e3*X/q**3*(erf(q/np.sqrt(2)/s)-np.sqrt(2/np.pi)*q/s*np.exp(-q*q/2/s/s))
        i = (slice(2, -2),)*3
        rows.append(dict(n=n, dx=dx, phi=float(np.abs(w.Phi/ex-1).max()), acc=float(np.abs(a-am)[i].max()/np.abs(am).max())))
    r['gaussian_ball'] = rows; dat('conv.dat', 'n phi acc', *[[x[k] for x in rows] for k in ('n', 'phi', 'acc')])
    r['observed_order'] = float(np.log(rows[1]['phi']/rows[-1]['phi'])/np.log(rows[-1]['n']/rows[1]['n']))
    # frame dragging of a rigidly rotating ball against the exact far-field shift -2 G J x r / (c^3 r^3)
    n = 96; dx = 8./n; ax = (np.arange(n)-n/2+.5)*dx; X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij'); q2 = X*X+Y*Y+Z*Z
    rho = np.exp(-q2/2/.25)*1e3; Om = 1e3; p = [-rho*Om*Y, rho*Om*X, 0*X]
    w = g.WeakField(rho, dx, momentum=p); J = (rho*Om*(X*X+Y*Y)).sum()*dx**3; far = (q2 > 9) & (q2 < 14)
    ref = -2*G*J/g.c**3*(-Y)/q2**1.5; r['frame_dragging_far_field_error'] = float(np.abs(w.shift[0]-ref)[far].max()/np.abs(ref[far]).max())
    # thin exponential disk
    Rs = np.linspace(0, 40, 4001); S = np.exp(-Rs/2)/(8*np.pi); Rq = np.linspace(.5, 14, 28)
    r['thin_disk_max_error'] = float(np.abs(g.disk_vc2(Rq, Rs, S, G=1)/g.freeman_vc2(Rq, 1, 2., G=1)-1).max())
    # failures are loud
    r['refusals'] = {}
    for nm, f in dict(purple=g.purple_density, newton=g.newton_constant_from_host, scalar_waves=lambda: g.binary_pdot(1e4, .1, 1, 1, 'scalar')).items():
        try: f()
        except g.MissingPhysics as e: r['refusals'][nm] = str(e)
    return r


def onesource():
    """One declared complete source -> rotation curve AND lens map. Demonstration, not a fit to any system."""
    from awut import gravity as g; kpc, Ms = g.kpc, g.Msun; r = {}; G = g.G
    Mb, A, B, Mp, ap, off = 5e10*Ms, 3*kpc, .4*kpc, 4e11*Ms, 14*kpc, 0*kpc
    def rho_mn(R, z): q = np.sqrt(z*z+B*B); return B*B*Mb/(4*np.pi)*(A*R*R+(A+3*q)*(A+q)**2)/((R*R+(A+q)**2)**2.5*q**3)
    def rho_pl(q2): return 3*Mp/(4*np.pi*ap**3)*(1+q2/ap**2)**-2.5
    out = []
    for n in (64, 128):
        L = 60*kpc; dx = L/n; ax = (np.arange(n)-n/2+.5)*dx; z = ax
        X, Y, Z = np.meshgrid(ax, ax, z, indexing='ij'); R = np.hypot(X, Y)
        # sub-cell averaging in z resolves the thin disk
        k = np.arange(8)/8-.4375; d = sum(rho_mn(R, Z+j*dx) for j in k)/8
        w = g.WeakField(d+rho_pl(X*X+Y*Y+Z*Z), dx)
        mid = n//2; acc = -np.gradient(w.Phi[:, mid-1:mid+1, mid-1:mid+1].mean((1, 2)), dx, edge_order=2)
        x = ax; m = (x > 3*kpc) & (x < 24*kpc); v = np.sqrt(-acc[m]*x[m]); xr = x[m]
        # exterior mass outside the box does not act inside only for spheres: compare with analytic full solution
        va = lambda x, M=Mb, P=Mp: np.sqrt(G*M*x**2/(x**2+(A+B)**2)**1.5+G*P*x**2/(x**2+ap**2)**1.5)
        out.append(dict(n=n, max_rel=float(np.abs(v/va(xr)-1).max())))
    r['rotation_solver_vs_analytic'] = out
    xs = np.linspace(.3, 24, 80)*kpc; dat('one_rot.dat', 'r total bar pur', xs/kpc, va(xs)/1e3, va(xs, P=0)/1e3, va(xs, M=0)/1e3); dat('one_rot_num.dat', 'r v', xr[::3]/kpc, v[::3]/1e3)
    # lens: same density projected (disk tilted edge-on-ish by projection along x), declared distances
    Dl, Ds, Dls = 700*g.Mpc, 1700*g.Mpc, 1270*g.Mpc; n = 320; dx = 60*kpc/n; ax = (np.arange(n)-n/2+.5)*dx; Y, Z = np.meshgrid(ax, ax, indexing='ij')
    los = np.sinh(np.linspace(-5, 5, 401)); los = los/los[-1]*300*kpc; wt = np.gradient(los)
    Sg = sum(rho_mn(np.hypot(Y, x), Z)*u for x, u in zip(los, wt)) + Mp*ap**2/(np.pi*(ap**2+Y*Y+Z*Z)**2)
    for scale in (1.,):
        L = g.lens_maps(Sg*scale, dx, Dl, Ds, Dls)
    i = (slice(8, -8),)*2; r['lens_kappa_from_deflection_rms'] = float(np.sqrt(np.mean((L['kappa_from_alpha']-L['kappa'])[i]**2))/L['kappa'][i].std())
    r['lens_kappa_max'] = float(L['kappa'].max()); r['sigma_cr'] = float(L['Sigma_cr'])
    a = ax/kpc; contours('kappa.dat', *np.meshgrid(a, a, indexing='ij'), L['kappa'], np.geomspace(.03, 1.5, 11)); contours('crit.dat', *np.meshgrid(a, a, indexing='ij'), L['detA'], [0.])
    s = slice(20, None, 28); gm = np.hypot(L['gamma1'], L['gamma2'])[s, s]; ph = .5*np.arctan2(L['gamma2'], L['gamma1'])[s, s]; YY, ZZ = Y[s, s]/kpc, Z[s, s]/kpc
    l = 14*np.minimum(gm, .12); m = np.hypot(YY, ZZ) > 4
    dat('shear.dat', 'x y dx dy', (YY-l*np.cos(ph))[m], (ZZ-l*np.sin(ph))[m], (2*l*np.cos(ph))[m], (2*l*np.sin(ph))[m])
    # circular check: Plummer lens alone, deflection against analytic
    M = Mp*ap**2/(np.pi*(ap**2+Y*Y+Z*Z)**2); q = g.lens_maps(M, dx, Dl, Ds, Dls); b = np.hypot(Y, Z); an = 4*G/g.c**2*Mp*b/(b*b+ap*ap)*Dls/Ds
    c_ = b < 12*kpc; r['plummer_deflection_error'] = float(np.abs(np.hypot(*q['alpha'])/an-1)[c_ & (b > 1*kpc)].max())
    r['declared'] = dict(baryons_Msun=5e10, purple_Msun=4e11, purple_scale_kpc=14, Dl_Mpc=700, Ds_Mpc=1700, Dls_Mpc=1270)
    return r


def strong():
    from awut import gravity as g; r = {}; T = {c: g.StaticExterior(c) for c in g.CLOSURES}
    m = g.GMsun/g.c**2; a, e, P = 5.7909e10, .205630, 87.9691
    cyr = 36525/P*180/np.pi*3600
    r['mercury'] = {c: float(T[c].precession(a/m, e)*cyr) for c in T}; r['mercury_first_order'] = float(6*np.pi*m/(a*(1-e*e))*cyr)
    r['mercury_linear_superposition'] = r['mercury_first_order']*(4-g.ppn_beta(0))/3; r['mercury_partial'] = {str(k): r['mercury_first_order']*(4-g.ppn_beta(k))/3 for k in (0, 4, 8)}
    c2 = np.linspace(0, 10, 41); dat('beta.dat', 'c2 beta adv', c2, 3-c2/4, r['mercury_first_order']*(4-(3-c2/4))/3)
    for c in T:
        rp, b = T[c].photon_sphere(); i = T[c].isco(); r[c] = dict(photon_isotropic=float(rp), photon_areal=float(T[c].areal(rp)), critical_impact=float(b), **{'isco_'+k: float(v) for k, v in i.items()})
        rr = np.geomspace(1000, rp*1.0005, 90); bb, al = np.array([T[c].deflection(x) for x in rr]).T; dat(f'defl_{c}.dat', 'b alpha weak', bb, al, 4/bb)
        bb, al = np.array([T[c].deflection(x) for x in (300., 1000., 3000.)]).T; r[c]['second_order_coefficient'] = [float(x) for x in (al-4/bb)*bb*bb]
        x = np.geomspace(1.02*T[c].rmin if c == 'tensor' else .12, 60, 160); dat(f'metric_{c}.dat', 'r A B', x, np.exp(T[c].lnA(x)), np.exp(T[c].lnB(x)))
    r['shadow_ratio'] = r['scalar']['critical_impact']/r['tensor']['critical_impact']; r['second_order_theory'] = dict(tensor=15*np.pi/4, scalar=4*np.pi)
    r['solar_limb'] = {c: float(T[c].deflection(6.957e8/m)[1]*180/np.pi*3600) for c in T}
    r['pulsar_B1913'] = dict(pdot=float(g.binary_pdot(27906.98, .617, 1.44, 1.39)))
    # ray paths past a compact body
    from scipy.integrate import solve_ivp
    for c in T:
        S = T[c]; seg = []
        for b0 in np.r_[np.arange(-12, -.1, 1.5), np.arange(1.5, 12.1, 1.5)]:
            f = lambda s, y: np.r_[y[2:], (lambda R, n2, d: n2*d*np.array(y[:2])/R)(np.hypot(*y[:2]), S.index(np.hypot(*y[:2]))**2, .5*(S.dlnB(np.hypot(*y[:2]))-S.dlnA(np.hypot(*y[:2]))))]
            ev = lambda s, y: np.hypot(y[0], y[1])-(.62 if c == 'tensor' else .3); ev.terminal = True
            far = lambda s, y: max(abs(y[0]), abs(y[1]))-18.5; far.terminal = True; far.direction = 1
            n0 = S.index(np.hypot(18, b0)); q = solve_ivp(f, (0, 60), [-18, b0, n0, 0], events=(ev, far), rtol=1e-8, max_step=.12)
            pts = [q.y[:2, 0]]
            for k in range(1, q.y.shape[1]):
                if np.hypot(*(q.y[:2, k]-pts[-1])) > .28: pts.append(q.y[:2, k])
            seg += ['%.4g %.4g' % tuple(x) for x in pts]+['']
        open(os.path.join(FIG, f'rays_{c}.dat'), 'w').write('x y\n'+'\n'.join(seg)+'\n')
    return r


def _disk_image(closure):
    """Thin equatorial disk seen at 78 deg: planar null geodesics, Keplerian emitters, intensity g^4 r^-3 (areal)."""
    from awut import gravity as g; S = g.StaticExterior(closure); W, H = 1520, 760; half = 19.5
    x = (np.arange(W)-W/2+.5)*2*half/W; y = (H/2-.5-np.arange(H))*2*half/W+.9; X, Y = np.meshgrid(x, y); b = np.hypot(X, Y); inc = np.radians(78)
    rin = S.isco()['r']; rout = 17.; bg = np.unique(np.r_[np.linspace(.05, 4.5, 60), np.linspace(4.5, 6.5, 900), np.linspace(6.5, 27, 320)])
    ph = np.linspace(0, 3.2*np.pi, 1400); h = ph[1]; u = np.zeros(len(bg)); du = 1/bg; U = np.zeros((len(ph), len(bg)))
    ulim = 1/(S.rmin*1.02) if closure == 'tensor' else 1/.25
    acc = lambda u, b: -u + np.where(u > 1e-9, (lambda r: S.index(r)**2*.5*(S.dlnB(r)-S.dlnA(r))*(-1/np.maximum(u, 1e-9)**2))(1/np.maximum(u, 1e-9)), 0)/b**2
    alive = np.ones(len(bg), bool)
    for k in range(1, len(ph)):                      # RK4 for u'' = -u + (1/2) d(n^2)/du / b^2
        f = lambda u_, d_: (d_, acc(np.clip(u_, 0, ulim), bg))
        a1, b1 = f(u, du); a2, b2 = f(u+h/2*a1, du+h/2*b1); a3, b3 = f(u+h/2*a2, du+h/2*b2); a4, b4 = f(u+h*a3, du+h*b3)
        nu, nd = u+h/6*(a1+2*a2+2*a3+a4), du+h/6*(b1+2*b2+2*b3+b4); alive &= (nu > 0) & (nu < ulim)
        u, du = np.where(alive, nu, 0), np.where(alive, nd, 0); U[k] = np.where(alive, u, 0)
    img = np.zeros_like(X); taken = np.zeros_like(X, bool); sa = Y/b      # position angle on the sky
    p0 = np.arctan2(1/np.tan(inc), -sa)     # first crossing: tan(phi) = cot(i)/sin(a)
    p0 = np.where(p0 < 0, p0+np.pi, p0); ib = np.interp(b, bg, np.arange(len(bg)))
    for n in range(3):
        kp = (p0+n*np.pi)/h; k0 = np.clip(kp.astype(int), 0, len(ph)-2); j0 = np.clip(ib.astype(int), 0, len(bg)-2); fk, fj = kp-k0, ib-j0
        c = [U[k0+i, j0+j] for i, j in ((0, 0), (1, 0), (0, 1), (1, 1))]; ok = np.min(c, 0) > 0
        uu = (1-fk)*(1-fj)*c[0]+fk*(1-fj)*c[1]+(1-fk)*fj*c[2]+fk*fj*c[3]; r = np.where(ok, 1/np.maximum(uu, 1e-9), 1e9)
        hit = ok & (r > rin) & (r < rout) & ~taken; rh = r[hit]; Om, _, _ = S.circular(rh); A, B = np.exp(S.lnA(rh)), np.exp(S.lnB(rh))
        red = np.sqrt(A-B*rh**2*Om**2)/(1+Om*(-X[hit])*np.sin(inc)); ra = S.areal(rh)
        img[hit] = red**4*ra**-2.2*np.clip((rout-rh)/3, 0, 1)*np.clip((rh-rin)/.35+.25, 0, 1); taken |= hit
    return img


def images():
    from PIL import Image; r = {}; ims = {c: _disk_image(c) for c in ('tensor', 'scalar')}; top = np.percentile(ims['tensor'][ims['tensor'] > 0], 99.93)
    stops = np.array([[0, 6, 14, 22], [.18, 24, 50, 74], [.42, 31, 90, 142], [.64, 150, 120, 120], [.8, 222, 150, 60], [.93, 250, 214, 140], [1, 255, 252, 240]], float)
    for c, im in ims.items():
        v = np.clip(im/top, 0, 1)**.42; rgb = np.stack([np.interp(v, stops[:, 0], stops[:, i]) for i in (1, 2, 3)], -1); rgb = rgb.reshape(380, 2, 760, 2, 3).mean((1, 3)).astype('uint8')
        f = os.path.join(FIG, f'disk_{c}.png'); Image.fromarray(rgb).quantize(128, dither=Image.Dither.NONE).save(f, optimize=True); r[c] = os.path.getsize(f)
    return dict(bytes=r)


def equiv():
    from awut import equivalence as q; d = q.load_ame(); r = {'nuclides': {}}
    rows = []
    for (el, A), v in d.items():
        f = q.fractions(*v); l = q.ledger(*v); r['nuclides'][f'{el}-{A}'] = dict(M_MeV=l['M'], **{k: float(x) for k, x in f.items()})
        if A > 1: rows.append((A, -1e3*f['n_binding'], 1e3*f['coulomb'], 1e3*f['electrons'], -l['n_binding']/A))
    dat('binding.dat', 'A nb coul el BA', *np.array(rows).T); b = q.coupling_bounds(d); r['bounds'] = {k: dict(delta=float(v['delta']), bound=float(v['bound'])) for k, v in b.items()}
    return r


def galaxies(path=None):
    from awut import galaxies as s; path = path or os.environ.get('SPARC_DIR') or os.path.join(HERE, 'data', 'sparc')
    try: d = s.load(path)
    except FileNotFoundError as e: return dict(skipped=str(e))
    r = {}; keep = {}
    for law in s.LAWS:
        for nm, ud, ub in (('population M/L 0.5/0.7', .5, .7), ('unit M/L', 1, 1)): r[f'{law} | {nm}'], keep[law, nm] = s.score(d, law, ud, ub)
    r['pressure-balance law | unit M/L, unsigned (baseline record)'], _ = s.score(d, 'pressure-balance law', 1, 1, signed=False)
    r['pressure-balance law | population M/L, all 175'], _ = s.score(d, 'pressure-balance law', .5, .7, min_points=1)
    r = json.loads(json.dumps(r, default=float)); P = 'population M/L 0.5/0.7'
    a, b, n0 = [np.array([x[2] for x in keep[k, P]]) for k in s.LAWS][1], [np.array([x[2] for x in keep[k, P]]) for k in s.LAWS][2], [np.array([x[2] for x in keep[k, P]]) for k in s.LAWS][0]
    q = np.linspace(0, 100, 101); dat('sparc_cdf.dat', 'q bar law mond', q, *[np.percentile(z, q) for z in (n0, a, b)])
    rows = sorted(keep['pressure-balance law', P], key=lambda x: x[2]/x[5]); r['paired_median_difference_law_minus_MOND'] = float(np.median(a-b))
    pick = [rows[int(f*(len(rows)-1))][0] for f in (.08, .5, .92)]+[rows[-1][0]]; r['shown'] = pick
    from awut.galaxies import g_bar, LAWS, KPC
    for i, n in enumerate(pick):
        x = d[n]; g, _ = g_bar(x, .5, .7); v = lambda L: np.sqrt(LAWS[L](g, 67.4)*x[:, 0]*KPC)/1e3
        dat(f'sparc_{i}.dat', 'r v e bar law', x[:, 0], x[:, 1], x[:, 2], v('baryons only'), v('pressure-balance law'))
    np.savetxt(os.path.join(RES, 'sparc_per_galaxy.csv'), [(x[1], x[2], x[3], x[4], x[5]) for x in keep['pressure-balance law', P]], fmt='%.4f', delimiter=',', header='points,rms,mean_residual,centred_rms,vmax (km/s); same order as names file', comments='# ')
    open(os.path.join(RES, 'sparc_names.txt'), 'w').write('\n'.join(x[0] for x in keep['pressure-balance law', P])+'\n')
    return r


def triad():
    r = {}; an = np.array([90, 210, 330])*np.pi/180; c = np.c_[np.cos(an), np.sin(an), 0*an]
    phi = lambda x, y, z: sum(1/np.sqrt((x-a)**2+(y-b)**2+z*z+1e-9) for a, b, _ in c)
    g = np.linspace(-1.9, 1.9, 381); X, Y = np.meshgrid(g, g); lv = 3*np.array([.55, .62, .7, .78, .86, .93, .98, 1.0, 1.03, 1.1, 1.25, 1.5, 1.9, 2.6])
    contours('triad_top.dat', X, Y, phi(X, Y, 0), lv); contours('triad_side.dat', X, Y, phi(0*X, X, Y), lv)
    h = 1e-3; H = np.array([[(phi(*(h*(np.eye(3)[i]+np.eye(3)[j])))-phi(*(h*(np.eye(3)[i]-np.eye(3)[j])))-phi(*(h*(np.eye(3)[j]-np.eye(3)[i])))+phi(*(-h*(np.eye(3)[i]+np.eye(3)[j]))))/(4*h*h) for j in range(3)] for i in range(3)])
    r['hessian'] = np.linalg.eigvalsh(H).tolist(); r['trace'] = float(np.trace(H)); return r


def atomsec():
    from awut import atoms; return {k: float(v) for k, v in atoms.compute().items()}


def railbound():
    from scipy import constants as K; hc = K.hbar*K.c/(1e9*K.e); Epl = np.sqrt(K.hbar*K.c**5/K.G)/(1e9*K.e)
    return {k: dict(E_QG2_GeV=E, a_max_m=float(np.sqrt(20)*hc/E), planck_lengths=float(np.sqrt(20)*Epl/E)) for k, E in dict(LHAASO_GRB221009A=7.3e11, Fermi_GRB090510=1.3e11).items()}


SECTIONS = dict(engine=engine, host=host, body=body, weak=weak, onesource=onesource, strong=strong, images=images, equivalence=equiv, galaxies=galaxies, triad=triad, atoms=atomsec, railbound=railbound)


def job(n):
    t = time.time(); r = SECTIONS[n](); json.dump(r, open(os.path.join(RES, n+'.json'), 'w'), indent=1, default=float); return n, time.time()-t


if __name__ == '__main__':
    a = sys.argv[1:]
    if '--sparc' in a: i = a.index('--sparc'); os.environ['SPARC_DIR'] = os.path.abspath(a[i+1]); del a[i:i+2]
    todo = a or list(SECTIONS); bad = 0
    with ProcessPoolExecutor(max_workers=max(1, min(len(todo), os.cpu_count() or 1))) as ex:
        fs = {ex.submit(job, n): n for n in todo}
        for f in as_completed(fs):
            try: print('%-12s %.1f s' % f.result(), flush=True)
            except Exception as e: bad += 1; print('FAILED', fs[f], repr(e), flush=True)
    sys.exit(bad > 0)

"""Tests of the revised Core. Symbolic tests are proofs of the stated algebra; numerical tests give a residual."""
import os, sys
import numpy as np, pytest, sympy as sp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from awut import MissingPhysics, atoms, body, engine as e, equivalence as eq, gravity as g, host as h


# ------------------------------------------------------------------ engine
def test_lock_is_gradient_flow_symbolic():
    th, d = sp.symbols('theta delta', real=True); w, a, tau = sp.symbols('w a tau', positive=True)
    V = -d*th-2*a*sp.sqrt(w)*sp.cos(th/2)**2+sp.Rational(2, 3)*a*w**sp.Rational(3, 2)
    assert sp.simplify(-sp.diff(V, th)-(d-a*sp.sqrt(w)*sp.sin(th))) == 0
    assert sp.simplify(-sp.sqrt(w)/(a*tau)*sp.diff(V, w)-(sp.cos(th/2)**2-w)/tau) == 0
    x = sp.symbols('x', positive=True)            # x = sin(theta/2), settled w = 1-x^2
    H = sp.hessian(V, (th, w)).det().subs(w, sp.cos(th/2)**2)
    ratio = sp.simplify((H/a**2).subs(th, 2*sp.asin(x)))
    assert sp.simplify(ratio-(1-3*x**2)*sp.simplify(ratio/(1-3*x**2))) == 0
    assert ratio.subs(x, 1/sp.sqrt(3)).equals(0) and ratio.subs(x, sp.Rational(1, 2)) > 0 and ratio.subs(x, sp.Rational(4, 5)) < 0


def test_poisson_commutation_symbolic():
    """|x|j and N are conserved by every energy E(|x| j, N) at fixed w, for the flow Zdot = -i dE/dZ*."""
    q1, p1, q2, p2 = sp.symbols('q1 p1 q2 p2', real=True)
    I1 = sp.sqrt(q1**2+p1**2)*(q1*p2-p1*q2); N = q1**2+p1**2+q2**2+p2**2
    br = lambda A, B: sum(sp.diff(A, q)*sp.diff(B, p)-sp.diff(A, p)*sp.diff(B, q) for q, p in ((q1, p1), (q2, p2)))
    assert sp.simplify(br(I1, N)) == 0


@pytest.mark.parametrize('gc,dl', [(3, 0), (.4, .3), (.025, .3)])
def test_closed_contact(gc, dl):
    s = [1, 0, 0, 0, .6, .5]; t, y = e.run_closed(s, gc, dl, 2., 12); _, p = e.run_probe(s, dl, 2., 12)
    E = np.array([e.closed_energy(y[:6, i], gc) for i in range(len(t))])
    assert np.abs(E+y[6]-y[7]-E[0]).max() < 1e-9 and np.abs((y[:4]**2).sum(0)-1).max() < 1e-9
    assert np.abs((y[:2]**2).sum(0)-(p[:2]**2).sum(0)).max() < 1e-9 and np.abs(y[4:6]-p[4:6]).max() < 1e-9
    assert np.diff(y[6]).min() >= 0


def test_circulation_blocks_complete_transfer():
    s = [np.sqrt(.9), 0, np.sqrt(.1)*np.cos(.8), np.sqrt(.1)*np.sin(.8), .6, .7]; t, y = e.run_closed(s, 3., 0, 2., 16)
    r = np.hypot(y[0], y[1]); I = r*(y[0]*y[3]-y[1]*y[2]); lo = np.sort(np.roots([-1, 1, 0, -I[0]**2]).real)[1]
    assert np.ptp(I) < 1e-9 and (r**2).min() > lo-1e-9 and (r**2).min() < lo+1e-3


def test_aligned_census_is_onto():
    for s in np.random.default_rng(3).dirichlet([1, 1, 1], 200):
        Is, Ib, u, v = e.ledger_shares(s); assert abs(Is/np.cosh(u)**2-s[0]) < 1e-12 and abs(Ib/np.cosh(v)**2-s[1]) < 1e-12


def test_unweighted_lock_energy_would_break_M1M4():
    """Negative control: weighting the lock energy by |x| instead of N creates circulation of order g."""
    th, w, G = .6, .5, .1; x, y = .8+0j, .6+0j; dx = -1j*G*e.v0(th, w)/(2*abs(x))*x
    assert abs((dx.conjugate()*y).imag) > 1e-3


# ------------------------------------------------------------------ host
def test_host_tensor_roundtrip():
    rng = np.random.default_rng(0)
    for _ in range(100):
        A = rng.normal(size=(3, 3))*.3; ga = np.eye(3)+A@A.T; b = rng.normal(size=3)*.3; m = np.zeros((4, 4))
        m[1:, 1:] = ga; m[0, 1:] = m[1:, 0] = ga@b; m[0, 0] = -1.3+b@ga@b; assert np.abs(h.metric_from_host(h.host_from_metric(m))-m).max() < 1e-12
    with pytest.raises(ValueError): h.metric_from_host(np.eye(4))


def test_checkerboard_and_bounds():
    i = np.arange(64)//16; c = np.where((i[:, None]+i[None]) % 2 == 0, 1., 9.); k = np.linalg.eigvalsh(h.effective_stiffness_2d(c, c)).mean()
    assert abs(k-3) < .01 and 1.8 < k < 5
    lay = np.repeat(np.where(np.arange(16) % 2 == 0, 1., 9.)[:, None], 16, 1); K = h.effective_stiffness_2d(lay, lay); assert np.allclose(np.diag(K), [1.8, 5])


def test_passive_medium_is_sublinear():
    """d<D>/d(load) = second derivative of a concave dissipation functional in the coefficients: never superlinear."""
    rng = np.random.default_rng(1); a, b = rng.uniform(.5, 2, (2, 8, 8)); f = lambda s: h.effective_stiffness_2d(a+s*b, a+s*b)[0, 0]
    assert f(.5) >= .5*(f(0)+f(1))-1e-12


# ------------------------------------------------------------------ body
@pytest.mark.parametrize('om', [.72, .8, .9])
def test_body_virial_and_inertia(om):
    o, _ = body.observables(om); assert abs(o['stress_trace'])/o['E'] < 1e-7 and abs(o['inertia']/o['E']-1) < 1e-7
    assert o['binding'] > 0


def test_static_lump_is_not_a_body():
    _, (r, f, _) = body.observables(.75); _, c = body.evolve_radial(r, f, .75, T=30, real_static=True); assert abs(c-c[0]).max() > .5*c[0]
    _, c = body.evolve_radial(r, f, .75, T=30); assert abs(c-c[0]).max() < 1e-2*c[0]


# ------------------------------------------------------------------ gravity
def test_ppn_symbolic():
    x, c2 = sp.symbols('x c2'); C = 1+4*x+c2*x**2; D = 1            # g_tt = -(D^3/C)^(1/2), g_ij = (C D)^(1/2) delta
    gtt = sp.series(sp.sqrt(D**3/C), x, 0, 3).removeO(); gij = sp.series(sp.sqrt(C*D), x, 0, 2).removeO()
    assert sp.expand(gtt.coeff(x, 1)+2) == 0 and gij.coeff(x, 1) == 2           # gamma = 1
    assert sp.simplify(gtt.coeff(x, 2)/2-(3-c2/4)) == 0                          # beta


def test_schwarzschild_host_trace_symbolic():
    x = sp.symbols('x', positive=True)                            # harmonic radius, x = GM/(r c^2)
    A, Brad, Btan = (1-x)/(1+x), (1+x)/(1-x), (1+x)**2; s = sp.sqrt(A*Brad*Btan**2)
    C, Dr, Dt = s/A, s/Brad, s/Btan
    assert sp.simplify(C-(1+x)**3/(1-x)) == 0 and sp.simplify(Dr-(1-x**2)) == 0 and sp.simplify(Dt-1) == 0


def test_strong_field_landmarks():
    T, S = g.StaticExterior('tensor'), g.StaticExterior('scalar')
    assert abs(T.photon_sphere()[1]-3*np.sqrt(3)) < 1e-9 and abs(S.photon_sphere()[1]-2*np.e) < 1e-9
    assert abs(T.isco()['areal']-6) < 1e-5 and abs(S.isco()['r']-3-np.sqrt(5)) < 1e-5
    for s, k in ((T, 15*np.pi/4), (S, 4*np.pi)): b, a = s.deflection(3000.); assert abs((a-4/b)*b*b/k-1) < 2e-3


def test_mercury():
    m = g.GMsun/g.c**2
    for c in g.CLOSURES: assert abs(g.StaticExterior(c).precession(5.7909e10/m, .20563)*36525/87.9691*180/np.pi*3600-42.98) < .01


def test_weak_solver_order_and_domain():
    from scipy.special import erf; err = []
    for n in (24, 48):
        dx = 8/n; a = (np.arange(n)-n/2+.5)*dx; X, Y, Z = np.meshgrid(a, a, a, indexing='ij'); r = np.sqrt(X*X+Y*Y+Z*Z); s = .7
        w = g.WeakField(1e3*np.exp(-r*r/2/s/s)/(2*np.pi*s*s)**1.5, dx); err.append(np.abs(w.Phi*r/(-g.G*1e3*erf(r/np.sqrt(2)/s))-1).max())
    assert np.log2(err[0]/err[1]) > 1.7
    with pytest.raises(ValueError): g.WeakField(-np.ones((4, 4, 4)), 1.)
    with pytest.raises(ValueError): g.WeakField(np.ones((8, 8, 8))*1e18, 1e5)


def test_stressed_static_body_has_no_far_stress_field():
    """Laue: conserved static stress has zero volume integral, so the B_ij monopole vanishes."""
    n = 64; dx = 8/n; a = (np.arange(n)-n/2+.5)*dx; X = np.meshgrid(a, a, a, indexing='ij'); f = np.exp(-sum(x*x for x in X)*1.5)
    d = lambda F, i: (np.roll(F, -1, i)-np.roll(F, 1, i))/(2*dx); lap = sum(d(d(f, k), k) for k in range(3))
    T = [[d(d(f, i), j)-(i == j)*lap for j in range(3)] for i in range(3)]
    div = sum(d(T[0][j], j) for j in range(3)); assert np.abs(div).max() < 1e-10 and max(abs(np.sum(T[i][j])) for i in range(3) for j in range(3)) < 1e-9


@pytest.mark.parametrize('f', [g.purple_density, g.newton_constant_from_host, lambda: g.binary_pdot(1e4, 0, 1, 1, 'scalar')])
def test_missing_physics_is_loud(f):
    with pytest.raises(MissingPhysics): f()


def test_pulsar(): assert abs(g.binary_pdot(27906.9795, .6171340, 1.438, 1.390)/-2.402e-12-1) < 1e-3


# ------------------------------------------------------------------ data-linked
def test_equivalence_and_atoms():
    b = eq.coupling_bounds(eq.load_ame()); assert b['coulomb']['bound'] < 1e-11 and b['n_binding']['bound'] < 1e-10
    a = atoms.compute(); assert a['lamb_shell'] == 0 and abs(a['bohr_residual']+9.32e-6) < 1e-7 and abs(a['dirac_residual']-2.88e-6) < 1e-7


def test_trace_lock_alone_is_a_chart_condition():
    """tr D = 3 A0 can be met by Schwarzschild through a choice of radial chart (4th order); with D isotropic it cannot."""
    x, a1, a2, a3, a4 = sp.symbols('x a1:5'); f = 1+a1*x+a2*x**2+a3*x**3+a4*x**4; dR = sp.expand(f-x*sp.diff(f, x)); A = 1-2*x/f
    tr = sp.series((A*f**2/dR+2*dR).subs({a1: 1, a2: 1, a4: 3}), x, 0, 5).removeO(); assert sp.expand(tr-3) == 0
    y = sp.symbols('y'); iso = sp.simplify(((1-y/2)/(1+y/2))*(1+y/2)**2); assert sp.expand(iso-1+y**2/4) == 0      # isotropic chart: D/A0 = 1 - y^2/4


def test_zero_circulation_turns_once_at_full_pending_share():
    """Signed real branch: y enters negative, passes through zero at R = N, then transfer runs to completion."""
    u0 = 1.3; t, s = e.run_closed([1/np.cosh(u0), 0, -np.tanh(u0), 0, 0., 1.], .7, 0., 2., 8., n=1601)
    R = s[0]**2+s[1]**2; k = R.argmax()
    assert np.abs(R-1/np.cosh(t-u0)**2).max() < 1e-8 and abs(R[k]-1) < 1e-4 and abs(t[k]-u0) < .006 and R[-1] < 1e-4

"""A complete localized body: the ledger-carrying soliton psi = f(r) exp(-i omega t).

L = |psi_t|^2 - |grad psi|^2 - U(|psi|^2),  U = s - b s^2 + d s^3 (s = |psi|^2; mass gap = 1, c = 1).
The sextic is the DECLARED minimal local model with a gain (locking) and a cost (admissibility) term.
It is not derived from M1-M6.  It exists here to test statements that need a complete body."""
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import brentq

B, D = 1.5, 1.0


def U(s, b=B, d=D): return s - b*s**2 + d*s**3
def dU(s, b=B, d=D): return 1 - 2*b*s + 3*d*s**2


def omega_min(b=B, d=D): return np.sqrt(1-b*b/(4*d))


def _shoot(f0, om, rmax, b, d, dense=False):
    def rhs(r, y): return [y[1], -2*y[1]/r + (dU(y[0]**2, b, d)-om**2)*y[0]]
    r0 = 1e-4; c = (dU(f0**2, b, d)-om**2)*f0/3
    ev1 = lambda r, y: y[0]; ev1.terminal = True
    ev2 = lambda r, y: y[1] - 1e-13; ev2.terminal = True; ev2.direction = 1
    return solve_ivp(rhs, (r0, rmax), [f0+c*r0**2/2, c*r0], method='DOP853', rtol=1e-12, atol=1e-14,
                     events=(ev1, ev2), dense_output=dense)


def profile(om, b=B, d=D, rmax=60., n=20001):
    """Ground-state profile by bisection on f(0); tail matched to exp(-kappa r)/r."""
    if not omega_min(b, d) < om < 1: raise ValueError('no localized state at this cadence')
    # turning value: effective potential -(U - om^2 s)/2 must be positive at start
    roots = np.roots([3*d, -2*b, 1-om**2]); hi = np.sqrt(max(roots.real))      # local max of -W
    r2 = np.roots([d, -b, 1-om**2]); lo = np.sqrt(min(r2.real))
    for _ in range(200):
        mid = .5*(lo+hi); s = _shoot(mid, om, rmax, b, d)
        if len(s.t_events[0]): hi = mid                 # crossed zero: overshoot
        else: lo = mid
        if hi-lo < 1e-15: break
    s = _shoot(lo, om, rmax, b, d, dense=True)
    k = np.sqrt(1-om**2); R = s.t[-1]
    t = np.linspace(1e-4, R, 4000); y = s.sol(t)
    # leave the shot where log-derivative best matches the exact tail
    err = np.abs(y[1]/y[0] + k + 1/t); m = np.where(y[0] < .05)[0]; i = m[np.argmin(err[m])]
    rc, fc = t[i], y[0][i]
    r = np.linspace(1e-4, max(rmax, rc+25/k), n); f = np.empty(n); fp = np.empty(n)
    a = r <= rc; yy = s.sol(r[a]); f[a], fp[a] = yy
    f[~a] = fc*rc/r[~a]*np.exp(-k*(r[~a]-rc)); fp[~a] = -f[~a]*(k+1/r[~a])
    return r, f, fp


def observables(om, b=B, d=D, **kw):
    r, f, fp = profile(om, b, d, **kw)
    I = lambda g: 4*np.pi*trapezoid(g*r*r, r)
    Ek, Eg, Eu, Q = I(om**2*f**2), I(fp**2), I(U(f*f, b, d)), 2*om*I(f*f)
    E = Ek+Eg+Eu
    stress = 3*Ek - Eg - 3*Eu                      # integral of T_ii
    return dict(omega=om, E=E, Q=Q, E_cadence=Ek, E_gradient=Eg, E_potential=Eu, stress_trace=stress,
                inertia=E+stress/3, inertia_cadence=2*Ek, inertia_gradient=2*Eg/3, inertia_potential=0.0,
                binding=1-E/Q, r_half=float(r[np.searchsorted(np.cumsum(f*f*r*r)/np.sum(f*f*r*r), .5)]),
                f0=float(f[0])), (r, f, fp)


def evolve_radial(r_prof, f_prof, om, amp=1.0, T=60., L=60., n=1200, b=B, d=D, real_static=False):
    """Leapfrog evolution of chi = r*psi with an absorbing layer; returns t, |psi|(core)."""
    dr = L/n; r = dr*np.arange(1, n+1); dt = .5*dr
    f = np.interp(r, r_prof, f_prof)*amp
    chi = (r*f).astype(complex); om_ = 0. if real_static else om
    sponge = 1.5*np.clip((r-.75*L)/(.25*L), 0, 1)**2
    def acc(c):
        lap = np.empty_like(c); lap[1:-1] = c[2:]-2*c[1:-1]+c[:-2]; lap[0] = c[1]-2*c[0]; lap[-1] = -2*c[-1]+c[-2]
        s = np.abs(c/r)**2
        return lap/dr**2 - dU(s, b, d)*c
    old = chi*np.exp(1j*om_*dt) if not real_static else chi + .5*dt**2*acc(chi)
    ts, core = [], []
    m = r < 1.0
    for k in range(int(T/dt)):
        new = (2*chi - (1-sponge*dt/2)*old + dt**2*acc(chi))/(1+sponge*dt/2)
        old, chi = chi, new
        if k % 8 == 0:
            ts.append(k*dt); core.append(float(np.mean(np.abs(chi[m]/r[m]))))
            if not np.isfinite(core[-1]) or core[-1] > 50: break
    return np.array(ts), np.array(core)

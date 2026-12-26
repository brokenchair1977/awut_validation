"""Contact engine.  Units: ledger = 1, time in 1/a where a is the bare contact rate."""
import numpy as np
from scipy.integrate import solve_ivp


# ---------------------------------------------------------------- lock potential (Theorem: M3-M4 are a gradient flow)
def lock_potential(theta, w, delta=0.0, a=1.0):
    """V = -delta*theta - 2a sqrt(w) cos^2(theta/2) + (2/3) a w^(3/2),  a = sqrt(q)|B|."""
    return -delta*theta - 2*a*np.sqrt(w)*np.cos(theta/2)**2 + (2/3)*a*w**1.5


def lock_rhs(t, s, delta, a, tau):
    th, w = s
    return [delta - a*np.sqrt(w)*np.sin(th), (np.cos(th/2)**2 - w)/tau]


def lock_dissipation(theta, w, delta, a, tau):
    dth, dw = lock_rhs(0, (theta, w), delta, a, tau)
    return dth**2 + (a*tau/np.sqrt(w))*dw**2


# ---------------------------------------------------------------- energetically closed rank-one exclusive contact
# state: Re x, Im x, Re y, Im y, theta, w, heat, work done by the detuning drive
# E = 2a sqrt(w)|x| j + g a N v0(theta, w),   j = Im(x* y),  N = |x|^2+|y|^2 (conserved ledger).
# The lock energy is weighted by N, so it only turns the common, unobservable phase of (x, y).
def v0(th, w):
    return -2*np.sqrt(w)*np.cos(th/2)**2 + (2/3)*w**1.5


def circulation(s):
    return s[0]*s[3]-s[1]*s[2]


def closed_energy(s, g, a=1.0):
    N = s[0]**2+s[1]**2+s[2]**2+s[3]**2
    return 2*a*np.sqrt(s[5])*np.hypot(s[0], s[1])*circulation(s) + g*a*N*v0(s[4], s[5])


def closed_rhs(t, s, g, delta, a, tau):
    """Zdot = -i dE/dZ*;  theta, w descend E with mobilities |x|/(gN) and sqrt(w)/(g a N tau).
    Theorem: if j = 0 initially, j = 0 always and the moduli, theta and w obey baseline M1-M4 exactly for EVERY g.
    Off that branch w receives the extra rate -|x| j/(g N tau)."""
    x, y, th, w = complex(s[0], s[1]), complex(s[2], s[3]), s[4], s[5]
    r, sw = abs(x), np.sqrt(w); N = r*r+abs(y)**2
    j = circulation(s); com = g*a*v0(th, w)
    dx = -a*sw*r*y - 1j*(a*sw*j/max(r, 1e-300) + com)*x
    dy = a*sw*r*x - 1j*com*y
    dth = delta - a*r*sw*np.sin(th)
    dE_dw = a*r*j/sw + g*a*N*(sw-np.cos(th/2)**2/sw)
    mob_w = sw/(g*a*N*tau)
    dw = -mob_w*dE_dw
    dE_dth = g*a*N*sw*np.sin(th)
    # power:  dE_lock/dt = dE_dth*dth + dE_dw*dw;  drive supplies dE_dth*delta, the rest is heat >= 0
    heat = r/(g*N)*dE_dth**2 + dw*dw/mob_w
    return [dx.real, dx.imag, dy.real, dy.imag, dth, dw, heat, dE_dth*delta]


def probe_rhs(t, s, delta, a, tau):
    """Baseline M1-M4 on the same contact (no back-reaction)."""
    x, y, th, w = complex(s[0], s[1]), complex(s[2], s[3]), s[4], s[5]
    r, sw = abs(x), np.sqrt(w)
    dx, dy = -a*sw*r*y, a*sw*r*x
    return [dx.real, dx.imag, dy.real, dy.imag, delta - a*r*sw*np.sin(th), (np.cos(th/2)**2 - w)/tau]


def run_closed(s0, g, delta, tau, T, a=1.0, n=400, rtol=1e-11):
    te = np.linspace(0, T, n)
    r = solve_ivp(closed_rhs, (0, T), list(s0)+[0., 0.], t_eval=te, args=(g, delta, a, tau), method='DOP853', rtol=rtol, atol=1e-13)
    assert r.success, r.message
    return r.t, r.y


def run_probe(s0, delta, tau, T, a=1.0, n=400, rtol=1e-11):
    te = np.linspace(0, T, n)
    r = solve_ivp(probe_rhs, (0, T), list(s0), t_eval=te, args=(delta, a, tau), method='DOP853', rtol=rtol, atol=1e-13)
    assert r.success, r.message
    return r.t, r.y


# ---------------------------------------------------------------- PSCE closed forms
def R_ringdown(u):
    return 1/np.cosh(u)**2


def R_star(X):
    return 2*X/(np.sqrt(X*X+4)+X)


def ledger_shares(Es, tol=1e-12):
    """Return one (I_s,I_b,u_s,u_b) realising target shares (E_R,E_P,E_B): the aligned census map is onto."""
    ER, EP, EB = Es
    assert min(Es) > 0 and abs(sum(Es)-1) < tol
    Is = ER + EB/2; Ib = EP + EB/2
    return Is, Ib, np.arccosh(np.sqrt(Is/ER)), np.arccosh(np.sqrt(Ib/EP))

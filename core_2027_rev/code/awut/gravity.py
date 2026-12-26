"""Conditional gravity solver.

Chain:  complete energy density -> host tensor H^{mu nu} -> metric -> clocks, orbits, rays, lens maps.

Two closures of the host response are implemented.  Neither is derived from M1-M6.
  'tensor' : H responds to the complete conserved stress-energy, its own included.  This IS general
             relativity (Landau-Lifshitz form); static vacuum exterior = Schwarzschild.
  'scalar' : trace-locked isotropic stiffness D = A0 and a shift-symmetric clock.  Static exterior is the
             exponential metric.  It has no tensor waves, so gravitational-wave data exclude it as a
             complete theory; it is kept because the baseline normalisation D = 3 D0 M/W implies it.
Inputs are never rotation speeds or lens data.  G is a declared calibration, not an output."""
import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.integrate import trapezoid
from scipy.optimize import brentq, minimize_scalar
from scipy import special as sc
from scipy import constants as K
from . import MissingPhysics

G, c = K.G, K.c
GMsun = 1.3271244e20                     # IAU 2015 nominal, m^3 s^-2
Msun = GMsun/G
pc = K.parsec; kpc = 1e3*pc; Mpc = 1e6*pc
CLOSURES = ('tensor', 'scalar')


def _closure(name):
    if name not in CLOSURES:
        raise ValueError(f'closure must be one of {CLOSURES}')
    return name


# ================================================================= laws AWUT does not yet supply
def purple_density(*a, **k):
    raise MissingPhysics('The Purple population (abundance, distribution, transport) needs the M6 census. '
                         'Pass an explicit, labelled density instead; it is then an input, not a prediction.')


def newton_constant_from_host(*a, **k):
    raise MissingPhysics('G needs the absolute host stiffness and the energy map (M5 normalisation).')


# ================================================================= weak field, arbitrary 3D density
def _isolated_convolve(src, kernel_r, dx, self_value):
    """Free-space convolution of src with kernel_r(r) on a cubic grid (Hockney doubling)."""
    n = np.array(src.shape); N = 2*n
    ax = [np.minimum(np.arange(m), m-np.arange(m))*dx for m in N]
    r = np.sqrt(sum(np.meshgrid(*[a**2 for a in ax], indexing='ij', sparse=True)))
    with np.errstate(divide='ignore'):
        ker = kernel_r(r)
    ker.flat[0] = self_value
    out = irfftn(rfftn(src, N)*rfftn(ker), N)
    return out[tuple(slice(0, m) for m in n)]*dx**src.ndim


CUBE_SELF = 2.3800774               # (1/dx^2) * integral over a cube of side dx of 1/r about its centre


class WeakField:
    """Weak static field of a complete energy density rho (kg/m^3, i.e. T00/c^2) on a cubic grid.

    momentum : optional (3,nx,ny,nz) momentum density rho*v -> shift (frame dragging)
    stress   : optional (3,3,nx,ny,nz) T_ij, must be conserved; without it the body is assumed stress-balanced
               and B_ij is set to zero (exact for the far field of every static isolated body, Theorem 7.4)."""

    def __init__(self, rho, dx, momentum=None, stress=None, G=G):
        rho = np.asarray(rho, float)
        if rho.ndim != 3: raise ValueError('rho must be a 3D grid')
        if not np.all(np.isfinite(rho)): raise ValueError('rho contains non-finite values')
        if rho.min() < 0: raise ValueError('negative energy density: supply a matched background subtraction explicitly')
        self.dx, self.G, self.rho = dx, G, rho
        inv = lambda s: _isolated_convolve(s, lambda r: 1/r, dx, CUBE_SELF/dx)
        self.Phi = -G*inv(rho)
        self.mass = rho.sum()*dx**3
        self.depth = float(-self.Phi.min()/c**2)
        if self.depth > 1e-3:
            raise ValueError(f'|Phi|/c^2 = {self.depth:.2e}: outside the weak domain of this routine')
        self.shift = None if momentum is None else np.array([-4*G/c**3*inv(p) for p in momentum])
        self.B = None if stress is None else np.array([[4*G/c**4*inv(stress[i][j]) for j in range(3)] for i in range(3)])

    # host tensor perturbations (A0 = 1)
    def host(self):
        """C/A0 - 1 = u, and D/A0 - 1 = B (zero without stress)."""
        return -4*self.Phi/c**2, self.B

    def potentials(self):
        """(Phi, Psi) with ds^2 = -(1+2Phi/c^2)c^2dt^2 + (1-2Psi/c^2)dx^2, first order."""
        if self.B is None: return self.Phi, self.Phi
        tr = np.einsum('iixyz->xyz', self.B); u = -4*self.Phi/c**2
        return c**2*(tr-u)/4, -c**2*(u + tr/3)/4        # isotropic part of the spatial metric

    def acceleration(self):
        return -np.array(np.gradient(self.potentials()[0], self.dx, edge_order=2))

    def index(self):
        P, S = self.potentials(); return 1-(P+S)/c**2

    def divergence_residual(self):
        """max |lap Phi - 4 pi G rho| / max(4 pi G rho) with the 7-point stencil, interior points."""
        P = self.Phi; L = sum(np.roll(P, s, a) for a in range(3) for s in (1, -1)) - 6*P
        i = (slice(2, -2),)*3; rhs = 4*np.pi*self.G*self.rho
        return float(np.abs(L[i]/self.dx**2-rhs[i]).max()/rhs.max())


# ================================================================= razor-thin axisymmetric disks
def disk_vc2(R, Rs, Sigma, G=G):
    """Circular speed squared of an axisymmetric thin disk (tabulated Sigma) by a Hankel transform."""
    kmax = 60/np.median(np.diff(Rs)); kmax = min(kmax, 400/Rs[np.searchsorted(np.cumsum(Sigma*Rs), .3*np.sum(Sigma*Rs))])
    k = np.linspace(0, kmax, 6001)[1:]; k = np.r_[1e-9*k[0], k]
    S = trapezoid(sc.j0(np.outer(k, Rs))*Sigma*Rs, Rs, axis=1)
    return 2*np.pi*G*R*trapezoid(S*k*sc.j1(np.outer(R, k)), k, axis=1)


def freeman_vc2(R, M, h, G=G):
    y = R/(2*h)
    return 2*G*M/h*y**2*(sc.i0(y)*sc.k0(y)-sc.i1(y)*sc.k1(y))


# ================================================================= lensing maps
def lens_maps(Sigma, dx, Dl, Ds, Dls, G=G):
    """Convergence, shear and deflection of a projected complete energy density (kg/m^2); angles in rad.
    gamma_PPN = 1 because the far-field stress monopole of a static isolated body vanishes."""
    S = np.asarray(Sigma, float)
    if S.ndim != 2 or S.min() < 0: raise ValueError('Sigma must be a non-negative 2D grid')
    n = np.array(S.shape); N = 2*n
    ax = [np.where(np.arange(m) < m/2, np.arange(m), np.arange(m)-m)*dx for m in N]
    X, Y = np.meshgrid(*ax, indexing='ij'); r2 = X**2+Y**2; r2[0, 0] = 1
    F = rfftn(S, N); a = []
    for q in (X, Y):
        ker = q/r2; ker[0, 0] = 0
        a.append(irfftn(F*rfftn(ker), N)[:n[0], :n[1]]*dx*dx*4*G/c**2)
    scr = c**2*Ds/(4*np.pi*G*Dl*Dls); f = Dls/Ds
    ax_, ay_ = a[0]*f, a[1]*f                                  # reduced deflection
    d = dx/Dl
    axx, axy = np.gradient(ax_, d, edge_order=2); ayx, ayy = np.gradient(ay_, d, edge_order=2)
    return dict(kappa=S/scr, alpha=(ax_, ay_), gamma1=(axx-ayy)/2, gamma2=(axy+ayx)/2,
                detA=(1-axx)*(1-ayy)-axy*ayx, kappa_from_alpha=(axx+ayy)/2, Sigma_cr=scr)


# ================================================================= static spherical exterior, exact in GM/(r c^2)
class StaticExterior:
    """ds^2 = -A(r) dt^2 + B(r)(dr^2 + r^2 dOmega^2), isotropic r in units of m = GM/c^2."""

    def __init__(self, closure='tensor'):
        self.closure = _closure(closure)
        if closure == 'tensor':
            self.lnA = lambda r: 2*np.log((1-.5/r)/(1+.5/r)); self.dlnA = lambda r: 2/(r*r*(1-.25/r**2))
            self.lnB = lambda r: 4*np.log1p(.5/r);            self.dlnB = lambda r: -2/(r*r*(1+.5/r))
            self.rmin = .5
        else:
            self.lnA = lambda r: -2/r; self.dlnA = lambda r: 2/r**2
            self.lnB = lambda r: 2/r;  self.dlnB = lambda r: -2/r**2
            self.rmin = 1e-3

    def index(self, r): return np.exp(.5*(self.lnB(r)-self.lnA(r)))
    def b_of(self, r): return r*self.index(r)
    def areal(self, r): return r*np.exp(.5*self.lnB(r))
    def redshift(self, r): return np.exp(-.5*self.lnA(r))-1

    def photon_sphere(self):
        f = lambda r: 1/r + .5*(self.dlnB(r)-self.dlnA(r))
        r = brentq(f, self.rmin*1.2 if self.closure == 'tensor' else .8, 20); return r, self.b_of(r)

    def deflection(self, r0):
        """Bending angle for closest approach r0; returns (impact parameter, angle), units m, rad."""
        # r = r0/(1-t^2) removes the turning-point singularity; geometric panels resolve orbits near the photon sphere
        x, w = np.polynomial.legendre.leggauss(40); e = np.r_[0, np.geomspace(1e-7, .5, 16), .75, 1.]
        t = np.concatenate([(b-a)/2*x+(a+b)/2 for a, b in zip(e[:-1], e[1:])]); wt = np.concatenate([(b-a)/2*w for a, b in zip(e[:-1], e[1:])])
        L = lambda r: .5*(self.lnB(r)-self.lnA(r)); r = r0/(1-t*t)
        q = np.expm1(2*(L(r)-L(r0)-np.log1p(-t*t)))               # (b(r)/b)^2 - 1
        ok = q > 0                                                 # rounding can spoil only t < 1e-7, weight < 1e-7
        if t[~ok].size and t[~ok].max() > 1e-6: raise ValueError('closest approach is not a turning point (inside the photon sphere)')
        return self.b_of(r0), 2*np.sum((wt*2*t/(1-t*t))[ok]/np.sqrt(q[ok]))-np.pi

    def circular(self, r):
        """Omega (1/m), E, L of circular geodesics."""
        A, B = np.exp(self.lnA(r)), np.exp(self.lnB(r)); a, be = self.dlnA(r), self.dlnB(r)
        W2 = A*a/(B*(2*r+r*r*be)); ut2 = 1/(A-B*r*r*W2)
        return np.sqrt(W2), A*np.sqrt(ut2), B*r*r*np.sqrt(W2*ut2)

    def isco(self):
        g = lambda r: self.circular(r)[1]
        s = minimize_scalar(g, bounds=(self.photon_sphere()[0]*1.05, 30), method='bounded', options=dict(xatol=1e-10))
        O, E, L = self.circular(s.x)
        return dict(r=s.x, areal=self.areal(s.x), Omega=O, efficiency=1-E, L=L)

    def precession(self, a, e):
        """Exact advance per orbit (rad) for semi-major axis a (units m, isotropic) and eccentricity e."""
        import mpmath as mp                       # planetary depths (1e-8) need more than double precision
        with mp.workdps(50):
            a, e = mp.mpf(a), mp.mpf(e); r1, r2 = a*(1-e), a*(1+e)
            if self.closure == 'tensor':
                A = lambda r: ((1-1/(2*r))/(1+1/(2*r)))**2; Bm = lambda r: (1+1/(2*r))**4
            else:
                A = lambda r: mp.exp(-2/r); Bm = lambda r: mp.exp(2/r)
            # E^2/A - L^2/(B r^2) = 1 at both turning points
            p1, q1, p2, q2 = 1/A(r1), 1/(Bm(r1)*r1**2), 1/A(r2), 1/(Bm(r2)*r2**2)
            E2, L2 = (q2-q1)/(p1*q2-p2*q1), (p2-p1)/(p1*q2-p2*q1)
            k = e/(a*(1-e*e))
            def f(x):                                 # u = u_mean + k cos x, dphi = |du| / (du/dphi)
                u = 1/(a*(1-e*e))+k*mp.cos(x); r = 1/u
                return k*mp.sin(x)/mp.sqrt(Bm(r)*(E2/A(r)-1)/L2-u*u)
            n = 48                                    # periodic-smooth integrand: midpoint rule converges geometrically
            return float(2*mp.pi/n*sum(f((i+mp.mpf(1)/2)*mp.pi/n) for i in range(n))-2*mp.pi)


def ppn_beta(c2):
    """beta when D/A0 = 1 and C/A0 = 1 + 4x + c2 x^2 + ..., x = GM/(rc^2) (isotropic chart)."""
    return 3-c2/4


# ================================================================= waves
def binary_pdot(Pb, e, m1, m2, closure='tensor'):
    """Orbital decay from quadrupole radiation (Peters 1964). Exists only for the tensor closure."""
    if _closure(closure) != 'tensor':
        raise MissingPhysics('The scalar closure has no transverse-traceless waves; detected GW polarisations exclude it.')
    T = GMsun/c**3
    fe = (1+73/24*e**2+37/96*e**4)/(1-e*e)**3.5
    return -192*np.pi/5*(2*np.pi*T/Pb)**(5/3)*fe*m1*m2/(m1+m2)**(1/3)

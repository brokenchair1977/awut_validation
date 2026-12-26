"""Host description: contact moments, homogenisation, and the host tensor H^{mu nu} = sqrt(-g) g^{mu nu}."""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl


# ---------------------------------------------------------------- contact moments
def moments(q, w, n):
    """W, signed first moment m, second moment M, traceless part Q for unit directions n (rows)."""
    k = np.asarray(q)*np.asarray(w)
    M = np.einsum('e,ei,ej->ij', k, n, n)
    W = np.trace(M)
    return W, np.einsum('e,ei->i', k, n), M, M - W*np.eye(3)/3


# ---------------------------------------------------------------- host tensor <-> metric (exact, any shift)
def metric_from_host(H):
    """g_{mu nu} from H^{mu nu}=sqrt(-g) g^{mu nu}; signature (-,+,+,+)."""
    d = np.linalg.det(H)
    if not d < 0:
        raise ValueError('host tensor is not Lorentzian: det H = %g' % d)
    return np.sqrt(-d)*np.linalg.inv(H)


def host_from_metric(g):
    return np.sqrt(-np.linalg.det(g))*np.linalg.inv(g)


# ---------------------------------------------------------------- effective stiffness of a periodic 2D bond network
def effective_stiffness_2d(kx, ky):
    """Solve the cell problem for bonds kx[i,j]:(i,j)-(i+1,j), ky[i,j]:(i,j)-(i,j+1). Returns 2x2 tensor."""
    n1, n2 = kx.shape; N = n1*n2
    idx = np.arange(N).reshape(n1, n2)
    a, b = idx.ravel(), np.roll(idx, -1, 0).ravel()
    c = np.roll(idx, -1, 1).ravel()
    kxv, kyv = kx.ravel(), ky.ravel()
    e = np.arange(N); o = np.ones(N)
    Gx = sp.csr_matrix((np.r_[-o, o], (np.r_[e, e], np.r_[a, b])), shape=(N, N))
    Gy = sp.csr_matrix((np.r_[-o, o], (np.r_[e, e], np.r_[a, c])), shape=(N, N))
    L = Gx.T@sp.diags(kxv)@Gx + Gy.T@sp.diags(kyv)@Gy
    L = L.tolil(); L[0, :] = 0; L[0, 0] = 1; L = L.tocsc()
    lu = spl.splu(L); out = np.zeros((2, 2))
    for i, (fx, fy) in enumerate([(1., 0.), (0., 1.)]):
        rhs = -(Gx.T@(kxv*fx) + Gy.T@(kyv*fy)); rhs[0] = 0
        p = lu.solve(rhs)
        out[0, i] = np.mean(kxv*(fx+Gx@p)); out[1, i] = np.mean(kyv*(fy+Gy@p))
    return out


def isotropic_symbol(k, a):
    """Exact finite-shift symbol of the isotropic host with rail length a."""
    x = np.asarray(k, float)*a
    return 6/a**2*(1-np.sinc(x/np.pi))

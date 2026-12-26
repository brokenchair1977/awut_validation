"""How completely must the host source count each form of energy?  Free-fall data answer this."""
import os, re
import numpy as np
from scipy import constants as K
U = K.physical_constants['atomic mass constant energy equivalent in MeV'][0]
ME = K.physical_constants['electron mass energy equivalent in MeV'][0]
MP = K.physical_constants['proton mass energy equivalent in MeV'][0]
MN = K.physical_constants['neutron mass energy equivalent in MeV'][0]
HERE = os.path.dirname(os.path.abspath(__file__))


def load_ame(path=os.path.join(HERE, '..', 'data', 'ame2020_subset.csv')):
    d = {}
    for l in open(path).read().splitlines()[1:]:
        el, Z, A, exc = l.split(',')[:4]; d[(el, int(A))] = (int(Z), int(A), float(exc)/1e3)
    return d


def ledger(Z, A, excess):
    """Atomic rest-energy ledger in MeV: nucleons, electrons, electronic binding, nuclear binding, Coulomb part."""
    M = A*U+excess
    Be = (14.4381*Z**2.39+1.55468e-6*Z**5.35)*1e-6
    if Z == 1: Be = 13.6057e-6
    Bn = Z*MP+(A-Z)*MN+Z*ME-Be-M
    Ec = 0.711*Z*(Z-1)/A**(1/3) if A > 1 else 0.
    return dict(M=M, nucleons=Z*MP+(A-Z)*MN, electrons=Z*ME, e_binding=-Be, n_binding=-Bn, coulomb=Ec)


def fractions(Z, A, excess):
    l = ledger(Z, A, excess); return {k: v/l['M'] for k, v in l.items() if k != 'M'}


# MICROSCOPE test masses (mass fractions); isotopes represented by the most abundant nuclide
TI = {('Ti', 48): .90, ('Al', 27): .06, ('V', 51): .04}
PT = {('Pt', 195): .90, ('Rh', 103): .10}
ETA, ETA_ERR = -1.5e-15, np.hypot(2.3e-15, 1.5e-15)


def mix(m, d):
    fs = [(w, fractions(*d[k])) for k, w in m.items()]
    return {k: sum(w*f[k] for w, f in fs) for k in fs[0][1]}


def coupling_bounds(d, nsig=2):
    a, b = mix(TI, d), mix(PT, d); out = {}
    for k in a:
        dq = a[k]-b[k]; out[k] = dict(delta=dq, bound=(abs(ETA)+nsig*ETA_ERR)/abs(dq))
    return out

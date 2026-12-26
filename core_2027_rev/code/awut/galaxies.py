"""SPARC correspondence.  DEVELOPMENT DATA: the law and its scale predate this file; nothing is fitted here."""
import glob, os
import numpy as np
KPC = 3.0856775814913673e19; C = 299792458.
HERE = os.path.dirname(os.path.abspath(__file__))


def load(path):
    out = {}
    for f in sorted(glob.glob(os.path.join(path, '*_rotmod.dat'))):
        out[os.path.basename(f).replace('_rotmod.dat', '')] = np.atleast_2d(np.loadtxt(f))
    if not out: raise FileNotFoundError(f'no SPARC rotmod files in {path}; run code/fetch_data.py')
    return out


def g_dagger(H0=67.4): return C*H0*1e3/(KPC*1e3)/(2*np.e)


def g_bar(d, ud, ub, signed=True):
    s = (lambda v: v*np.abs(v)) if signed else np.square
    g = (s(d[:, 3])+ud*s(d[:, 4])+ub*s(d[:, 5]))*1e6/(d[:, 0]*KPC)
    return np.clip(g, 1e-30, None), int(np.sum(g <= 0))


LAWS = {
    'baryons only': lambda g, H0: g,
    'pressure-balance law': lambda g, H0: g/(-np.expm1(-np.sqrt(g/g_dagger(H0)))),
    'simple MOND, a0=1.2e-10': lambda g, H0: g/2+np.sqrt(g*g/4+g*1.2e-10)}


def score(data, law, ud, ub, signed=True, H0=67.4, min_points=6):
    rows, E, V, S, clip = [], [], [], [], 0
    for n, d in data.items():
        if len(d) < min_points: continue
        gb, k = g_bar(d, ud, ub, signed); clip += k
        v = np.sqrt(LAWS[law](gb, H0)*d[:, 0]*KPC)/1e3; e = v-d[:, 1]
        rows.append((n, len(d), np.sqrt(np.mean(e**2)), np.mean(e), np.std(e), np.max(d[:, 1])))
        E.append(e); V.append(d[:, 1]); S.append(np.abs(e) <= 2*d[:, 2])
    E, V, S = map(np.concatenate, (E, V, S)); r = np.array([x[2] for x in rows])
    return dict(galaxies=len(rows), points=len(E), median_rms=np.median(r), pooled_rms=np.sqrt(np.mean(E**2)),
                within5=100*np.mean(np.abs(E) <= .05*V), within_2sigma=100*np.mean(S), clipped=clip,
                offset_dominated=int(sum(x[3]**2 > x[4]**2 for x in rows)),
                median_centered=np.median([x[4] for x in rows])), rows

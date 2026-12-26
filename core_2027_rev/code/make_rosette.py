#!/usr/bin/env python3
"""TikZ data for the contact-moment figure: 3D contact directions and the ellipsoid of the second moment (orthographic view)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from awut.host import moments
F = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'manuscript', 'figs')
az, el = np.radians(32), np.radians(20)
ex = np.array([-np.sin(az), np.cos(az), 0]); ez = np.array([-np.sin(el)*np.cos(az), -np.sin(el)*np.sin(az), np.cos(el)]); view = np.cross(ex, ez)
rng = np.random.default_rng(11); k = np.arange(26)+.5; z = 1-2*k/26; p = np.pi*(1+5**.5)*k
base = np.c_[np.sqrt(1-z*z)*np.cos(p), np.sqrt(1-z*z)*np.sin(p), z]; out = []; info = []
for i, (nm, f) in enumerate([('uniform', lambda n: 1+0*n[:, 0]), ('stretched', lambda n: .35+1.9*n[:, 2]**2), ('drifting', lambda n: 1+.85*n[:, 1])]):
    w = f(base); w = w/w.sum(); W, m, M, Q = moments(w, np.ones(26), base); x0 = 5.0*i; S = 1.3
    o = lambda v: (x0+S*float(v@ex), S*float(v@ez)); order = np.argsort(base@view); g = []
    e, V = np.linalg.eigh(M); A = V@np.diag(np.sqrt(3*e))@V.T
    for j in order:
        c = 'awBlue'; x, y = o(base[j]*(.55+18*w[j]*.62)); d = .5+.5*(base[j]@view+1)/2
        g.append(r'\draw[%s!%d,line width=%.2fpt] (%.3f,0)--(%.3f,%.3f);\fill[%s!%d] (%.3f,%.3f) circle (%.2fpt);' % (c, 100*d, .5+22*w[j], x0, x, y, c, 100*d, x, y, 1+20*w[j]))
    # silhouette of the ellipsoid {A u}: in the image plane it is P A A^T P^T
    P = np.vstack([ex, ez]); q, U = np.linalg.eigh(P@A@A.T@P.T); t = np.linspace(0, 2*np.pi, 60); c = (U@np.diag(np.sqrt(q))@np.vstack([np.cos(t), np.sin(t)])).T*S*1.18
    out.append(r'\fill[awSlate!18] '+'--'.join('(%.3f,%.3f)' % (x0+a, b) for a, b in c)+'--cycle;')
    out += g
    if np.linalg.norm(m) > .02: x, y = o(m*6.4); out.append(r'\draw[-{Stealth[length=6pt]},awRed,line width=1.6pt] (%.3f,0)--(%.3f,%.3f) node[lab,text=awRed,right] {$m$};' % (x0, x, y))
    info.append((nm, W, np.linalg.norm(m), e.tolist()))
    out.append(r'\node[lab,align=center] at (%.2f,-2.45) {\textbf{%s}\\$\operatorname{eig}M/W=(%.2f,%.2f,%.2f)$\\$|m|/W=%.2f$};' % (x0, ('Isotropic host', 'Stretched host', 'Drifting host')[i], *(e/W), np.linalg.norm(m)/W))
open(os.path.join(F, 'moments.tex'), 'w').write('\\begin{tikzpicture}[x=1cm,y=1cm]\n'+'\n'.join(out)+'\n\\end{tikzpicture}\n'); print(info)

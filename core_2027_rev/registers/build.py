"""Claim, equation, symbol, supersession and figure registers.

Run from anywhere after the Core has been compiled:  python3 registers/build.py
Writes CSV/JSON files here and LaTeX tables for the Supplement, and FAILS if
  * a numbered statement of the Core is missing from the register, or a registered label does not exist;
  * a standing is stronger than that of its weakest parent;
  * a numbered equation or a figure of the Core is unregistered.
standing: 4 mathematics only | 3 rests on premises A1-A5 | 2 rests on a hypothesis | 1 declared model, imported law or measured input
"""
import csv, glob, json, os, re, sys
R = os.path.dirname(os.path.abspath(__file__)); M = os.path.join(R, '..', 'manuscript')
STAND = {4: 'mathematics', 3: 'premises', 2: 'hypothesis', 1: 'model or import'}
C = [  # label, short statement, class, own cap, parents, evidence
 ('pr:ledger', 'One finite conserved ledger with disjoint budgets', 'premise', 3, '', 'assumed'),
 ('pr:exchange', 'Reversible exchange from a phase-invariant energy', 'premise', 3, '', 'assumed'),
 ('pr:relax', 'Phase and compliance descend the same energy; released energy is heat', 'premise', 3, '', 'assumed'),
 ('pr:host', 'Host state is the set of unnormalized contact moments', 'premise', 3, '', 'assumed'),
 ('pr:data', 'Initial shares, amplitudes, phases and directions are supplied', 'premise', 3, '', 'assumed'),
 ('hyp:onemetric', 'Matter and light respond to one host metric', 'hypothesis', 2, 'pr:host', 'bounded by free-fall and wave-speed tests'),
 ('thm:capacity', 'Opposed load never exceeds one', 'theorem', 3, 'pr:ledger pr:exchange', 'proof; 1e5-sample check, largest load 0.9996'),
 ('prop:quarter', 'Quarter-cycle order in conservative transfer at fixed participation', 'proposition', 4, '', 'proof'),
 ('thm:lock', 'M3-M4 are a gradient flow; stability and fold', 'theorem', 4, '', 'proof; symbolic test'),
 ('thm:closed', 'Closed contact: invariants, heat balance, exact M2-M4 branch', 'theorem', 3, 'pr:exchange pr:relax', 'proof; symbolic test; six integrations'),
 ('cor:turn', 'Turning points with and without circulation', 'corollary', 3, 'thm:closed', 'proof; five integrations'),
 ('prop:census', 'Any three shares can be produced: no abundance prediction', 'proposition', 3, 'thm:closed', 'proof; residual 4e-16'),
 ('prop:ringdown', 'Aligned ring-down sech^2, tanh^2', 'proposition', 3, 'thm:closed', 'proof; carried from the earlier edition'),
 ('prop:rstar', 'Stationary share of a contact turned at constant rate', 'proposition', 3, 'thm:closed', 'proof; carried from the earlier edition'),
 ('nogo:passive', 'Energy-minimizing host stiffness cannot rise with gradient', 'exclusion', 4, '', 'proof; numerical test'),
 ('thm:metric', 'Host tensor determines one four-dimensional metric', 'theorem', 4, '', 'proof; 500 random cases, 2e-15'),
 ('prop:rail', 'Rail dispersion and length bound', 'proposition', 1, 'hyp:onemetric', 'symbol exact; published dispersion limits imported'),
 ('prop:triad', 'Triad saddle and its anisotropy condition', 'proposition', 4, '', 'proof; finite-difference Hessian'),
 ('nogo:earnshaw', 'No static harmonic trap; no size for inverse-distance energy', 'exclusion', 4, '', 'proof'),
 ('prop:inertia', 'Complete body: zero integrated stress and inertia equal to energy', 'proposition', 1, '', 'proof for the declared model; 16 solutions, 2e-9'),
 ('prop:em', 'U(1) lattice electrodynamics from incidence and a quadratic energy', 'proposition', 1, 'pr:host', 'proof; quadratic energy declared; carried test records'),
 ('cor:hydrogen', 'Hydrogen shell with measured inputs', 'correspondence', 1, '', 'standard theory'),
 ('hyp:response', 'Host moments respond to the matching moments of stress-energy', 'hypothesis', 2, 'pr:host', 'assumed'),
 ('thm:laue', 'Equal potentials for isolated static bodies', 'theorem', 2, 'hyp:response thm:metric', 'proof; far-field stress test'),
 ('nogo:linear', 'Linear superposition of capacity gives 1/3 of the Mercury advance', 'exclusion', 1, 'thm:metric', 'proof; compared with measured advance'),
 ('cond:scalar', 'Scalar completion: exponential metric', 'conditional', 1, 'thm:metric', 'proof from conditions a-c; excluded as complete theory by waves'),
 ('cond:tensor', 'Tensor completion: general relativity', 'conditional', 1, 'hyp:response thm:metric', 'imported'),
]
E = [  # label, content, class
 ('eq:m34', 'M3 and M4 rate laws', 'law'), ('eq:V', 'lock energy at fixed participation', 'derived'), ('eq:E', 'energy of the closed contact', 'law'),
 ('eq:turn', 'pending occupation with circulation', 'derived'), ('eq:rstar', 'stationary share and its sensitivity', 'derived'), ('eq:sgh', 'aggregation of coherent histories', 'identity'),
 ('eq:L', 'long-wavelength host Lagrangian', 'derived from declared couplings'), ('eq:moments', 'capacity, shift and stiffness as moments', 'definition'), ('eq:h', 'host tensor', 'definition'),
 ('eq:metric', 'metric from host tensor', 'identity'), ('eq:weak', 'weak clock and space potentials', 'identity to first order'), ('eq:railsym', 'rail dispersion', 'identity'),
 ('eq:qball', 'declared body model', 'model'), ('eq:inertia', 'inertia of a complete body', 'derived'), ('eq:response', 'linear host response', 'hypothesis'),
 ('eq:newton', 'potential, active mass, calibration of the response constant', 'derived from hypothesis; G measured'), ('eq:beta', 'second-order clock coefficient', 'identity'),
 ('eq:exp', 'exponential metric', 'conditional'), ('eq:rar', 'pressure-balance law', 'empirical correspondence')]
F = [  # file, new or redrawn, source of content, status, replaces
 ('architecture', 'logical structure', 'text', 'Fig. 1.1 (TikZ), 32_scale_map'), ('ordering', 'nonmetric schematic', 'text', 'Fig. 2.2 (TikZ), 01_genealogy'),
 ('contact', 'calculated', 'run_all.py engine', '05_lock_memory'), ('closure', 'calculated', 'run_all.py engine', 'new'), ('psce', 'calculated', 'closed form', '04_ringdown, 06_rotating'),
 ('moments', 'calculated', 'make_rosette.py', 'new'), ('homog', 'calculated', 'run_all.py host', 'new'), ('triad', 'calculated', 'run_all.py triad', '10_triwells, 31_proton_multiview'),
 ('body', 'calculated, declared model', 'run_all.py body', 'new'), ('atoms', 'standard theory', 'run_all.py atoms', '33_hydrogen_shell'), ('chain', 'logical structure', 'text', 'Fig. 13.1 (TikZ)'),
 ('beta', 'calculated', 'run_all.py strong', '25_metric (extended to second order)'), ('rays', 'calculated', 'run_all.py strong', 'new'), ('strong', 'calculated; two published intervals', 'run_all.py images, strong', 'new'),
 ('equiv', 'measured masses; derived bound', 'run_all.py equivalence', 'new'), ('conv', 'calculated', 'run_all.py weak, onesource', 'new'), ('lens', 'calculated, declared inputs', 'run_all.py onesource', '24_rotation_lensing'),
 ('sparc', 'measured data, development', 'run_all.py galaxies', 'new')]
S = [('N', 'ledger of a contact', '1'), ('R, r', 'pending share, pending occupation', '1'), ('O', 'realized share', '1'), ('x, y', 'pending and realized amplitudes', 'ledger^1/2'), ('theta', 'relative phase', 'rad'),
 ('p', 'opposition sin^2(theta/2)', '1'), ('w', 'compliance', '1'), ('a', 'bare contact rate', '1/time'), ('tau', 'memory time', 'time'), ('delta', 'detuning', '1/time'), ('g', 'lock to transfer energy ratio', '1'),
 ('epsilon', 'circulation |x| Im(x* y)', 'ledger^3/2'), ('u (engine)', 'exposure', '1'), ('X', 'turning rate per exposure', '1'), ('C, s^i, D^ij', 'host capacity, shift, stiffness', 'relative to A0'), ('h^{mu nu}', 'host tensor', '1'),
 ('u, B^ij (gravity)', 'first-order disturbance of C and D', '1'), ('Phi, Psi', 'clock and space potentials', 'm^2/s^2'), ('kappa_0, kappa_1, kappa_s', 'response constants', 'm/J'), ('m', 'GM/c^2', 'm'), ('c_2', 'second-order capacity coefficient', '1'),
 ('ell', 'rail length', 'm'), ('omega, Q', 'cadence and charge of the declared body', 'mass-gap units'), ('g_dagger', 'pressure-balance acceleration', 'm/s^2')]
OLD = [('post:quarter', 'Quarter-cycle ordering', 'demoted', 'now a consequence of transfer at fixed participation', 'prop:quarter'),
 ('post:ledger', 'Finite universe and ledger', 'retained', 'stated with disjoint budgets', 'pr:ledger'), ('post:space', 'SPACE as restoring relationship', 'interpretation only', 'no result of the Core uses it', ''),
 ('prop:remainder', 'Terminal remainder', 'retained, reworded', 'a turning point under the transfer law; reaching it is an initial datum', 'cor:turn'), ('prop:sdot', 'M1 load derivative and guardrail', 'superseded', 'capacity follows from disjoint budgets', 'thm:capacity'),
 ('thm:norm', 'M2 conservation', 'retained', 'the ledger, not the energy', 'thm:closed'), ('thm:m4kernel', 'M4 kernel', 'retained', '', 'thm:lock'), ('prop:operating', 'Operating points and fold', 'retained, extended', 'energy and stability added', 'thm:lock'),
 ('cond:fourthirds', 'Triad memory ratio 4/3', 'not used', 'rests on an adopted compliance scale', ''), ('thm:ringdown', 'Exclusive ring-down', 'retained', '', 'prop:ringdown'), ('thm:twosided', 'Two-sided exchange', 'retained', 'the circulation-free case; with circulation the turn lies below R = 1', 'cor:turn'),
 ('prop:Rstar', 'Persistent equilibrium', 'retained, qualified', 'fixed-rate turning is unstable', 'prop:rstar'), ('cond:leastreturn', 'Least return', 'not used', 'a selection rule without derivation', ''), ('thm:sgh', 'SGH identity', 'retained', '', 'eq:sgh'),
 ('prop:sgheffective', 'Mean is not effective', 'retained, extended', 'exact checkerboard test added', 'fig:homog'), ('thm:isotropic', 'Isotropic Blue is unique', 'retained, qualified', 'unique within one class of finite-shift symbols; now gives a length bound', 'prop:rail'),
 ('prop:harmonic', 'Harmonic exterior', 'retained', 'standard potential theory', 'eq:response'), ('cor:triad', 'Pair and triad', 'retained', '', 'prop:triad'), ('hyp:restmass', 'Rest energy is retained realization', 'hypothesis, not used', 'no energy map', 'sec:m5'),
 ('hyp:family', 'Families differ in retained depth', 'hypothesis, not used', 'no mass is calculated', 'sec:em'), ('corr:koide', 'Lepton mass relation', 'not used', 'empirical relation, not derived', ''), ('prop:maxwell', 'Maxwell form', 'retained, qualified', 'identity plus assumed quadratic energy', 'prop:em'),
 ('thm:hydrogen', 'Hydrogenic spectrum', 'correspondence', 'standard theory with measured inputs', 'cor:hydrogen'), ('cond:K3', 'Boundary-work minimum', 'not used', 'no energy in MeV', ''), ('hyp:gravity', 'Gravitation is realized routing', 'replaced', 'explicit response hypothesis', 'hyp:response'),
 ('prop:metricinverse', 'Metric inverse without shift', 'extended', 'full tensor including shift', 'thm:metric'), ('prop:weak', 'Weak potentials', 'retained, extended', 'anisotropic stiffness', 'eq:weak'), ('cond:deflection', 'Light deflection with free split', 'strengthened', 'the split is fixed at one for isolated static bodies', 'thm:laue'),
 ('hyp:aggregatelens', 'Aggregate lensing', 'hypothesis', 'the density is an input', 'sec:cross'), ('cond:rotlens', 'Joint rotation and lensing', 'retained', 'now a solver', 'fig:lens'), ('corr:rar', 'Pressure-balance law', 'correspondence', 'performs as simple MOND', 'eq:rar'),
 ('prop:hubble', 'Expansion kinematics', 'retained', 'kinematics only', '')]


def labels(aux):
    t = open(aux, encoding='utf8').read(); return {a: (n, p) for a, n, p in re.findall(r'\\newlabel\{([^}@]+)\}\{\{([^}]*)\}\{(\d+)\}', t)}


def main():
    L = labels(os.path.join(M, 'AWUT_Core.aux')); T = {f: open(f, encoding='utf8').read() for f in glob.glob(os.path.join(M, 'sections', '*.tex'))}; txt = '\n'.join(T.values()); bad = []
    env = 'premise|hypothesis|theorem|proposition|corollary|conditional|correspondence|nogo'
    have = set(re.findall(r'\\begin\{(?:' + env + r')\}(?:\[[^\]]*\])?\s*\\label\{([^}]+)\}', txt)); n = len(re.findall(r'\\begin\{(?:' + env + r')\}', txt))
    if n != len(have): bad.append(f'{n} statements but {len(have)} labelled')
    reg = {c[0]: c for c in C}
    bad += [f'unregistered statement {x}' for x in have - set(reg)] + [f'registered but absent {x}' for x in set(reg) - have]
    for l, _, _, cap, par, _ in C:
        bad += [f'{l}: standing {cap} exceeds parent {p}' for p in par.split() if cap > reg[p][3]]
        used = [k for k, c in enumerate(C) if c[0] in par.split()]
        if used and max(used) > [c[0] for c in C].index(l): bad.append(f'{l}: parent listed later (cycle?)')
    eqs = set(re.findall(r'\\label\{(eq:[^}]+)\}', txt)); nn = len(re.findall(r'\\begin\{equation\}', txt))
    if nn != len(eqs): bad.append(f'{nn} numbered equations but {len(eqs)} labels')
    bad += [f'equation register mismatch {x}' for x in eqs ^ {e[0] for e in E}]
    bad += [f'figure register mismatch {x}' for x in set(re.findall(r'\\input\{figs/([^}]+)\}', txt)) ^ {f[0] for f in F}]
    bad += [f'no number in aux for {x}' for x in [*reg, *eqs] if x not in L] + [f'successor {o[4]} unknown' for o in OLD if o[4] and o[4] not in L]
    if bad: print('\n'.join(bad)); sys.exit(1)
    order = {f: i+1 for i, f in enumerate(re.findall(r'\\input\{figs/([^}]+)\}', '\n'.join(T[k] for k in sorted(T))))}
    kind = {'pr': 'Premise', 'hyp': 'Hypothesis', 'thm': 'Theorem', 'prop': 'Proposition', 'cor': 'Corollary', 'cond': 'Conditional result', 'nogo': 'Exclusion'}
    nm = lambda l: ('Correspondence' if reg[l][2] == 'correspondence' else kind[l.split(':')[0]]) + ' ' + L[l][0]
    claims = [dict(label=c[0], number=nm(c[0]), page=int(L[c[0]][1]), statement=c[1], cls=c[2], standing=STAND[c[3]], parents=[nm(p) for p in c[4].split()], evidence=c[5]) for c in C]
    equations = [dict(label=e[0], number=int(L[e[0]][0]), page=int(L[e[0]][1]), content=e[1], cls=e[2]) for e in E]; equations.sort(key=lambda e: e['number'])
    figs = sorted((dict(number=order[f[0]], source_file=f'manuscript/figs/{f[0]}.tex', status=f[1], generated_by=f[2], replaces=f[3]) for f in F), key=lambda f: f['number'])
    syms = [dict(symbol=a, meaning=b, unit=c) for a, b, c in S]
    pre = {'sec': 'Section', 'eq': 'Equation', 'fig': 'Figure'}
    old = [dict(old_label=a, old_title=b, disposition=c, reason=d, successor='' if not e else nm(e) if e in reg else f"{pre[e.split(':')[0]]} {L[e][0]}") for a, b, c, d, e in OLD]
    for name, rows in dict(claims=claims, equations=equations, figures=figs, symbols=syms, supersession=old).items():
        json.dump(rows, open(os.path.join(R, name+'.json'), 'w'), indent=1, ensure_ascii=False)
        with open(os.path.join(R, name+'.csv'), 'w', newline='') as fh:
            w = csv.DictWriter(fh, rows[0].keys(), lineterminator='\n'); w.writeheader(); [w.writerow({k: '; '.join(v) if isinstance(v, list) else v for k, v in r.items()}) for r in rows]
    esc = lambda s: re.sub(r'([_%&#])', r'\\\1', str(s)).replace('^2', r'\textsuperscript{2}')
    lt = lambda spec, head, rows: '\\begin{longtable}{@{}'+spec+'@{}}\n\\toprule '+head+'\\\\\\midrule\\endhead\n\\bottomrule\\endfoot\n'+'\n'.join(' & '.join(r)+r'\\' for r in rows)+'\n\\end{longtable}\n'
    col = lambda *w: ''.join('>{\\raggedright\\arraybackslash}p{%scm}' % x for x in w)
    G = os.path.join(M, 'generated'); os.makedirs(G, exist_ok=True)
    open(os.path.join(G, 'claims.tex'), 'w').write(lt(col(2.6, 5.0, 1.9, 2.5, 3.0), 'Statement & Content & Standing & Parents & Evidence', [[r['number'], esc(r['statement']), r['standing'], esc(', '.join(r['parents'])) or '---', esc(r['evidence'])] for r in claims]))
    open(os.path.join(G, 'supersession.tex'), 'w').write(lt('l'+col(4.0, 2.6, 4.6, 2.6), 'Earlier & Title & Disposition & Reason & Now', [[r'\ref{%s}' % r['old_label'], esc(r['old_title']), esc(r['disposition']), esc(r['reason']) or '---', esc(r['successor']) or '---'] for r in old]))
    open(os.path.join(G, 'figures.tex'), 'w').write(lt('r'+col(4.3, 4.6, 5.6), 'Fig. & Status & Generated by & Replaces (file of the earlier edition)', [[str(r['number']), esc(r['status']), esc(r['generated_by']), esc(r['replaces'])] for r in figs]))
    print(f'registers consistent: {len(claims)} statements, {len(equations)} equations, {len(figs)} figures, {len(old)} earlier statements mapped')


if __name__ == '__main__': main()

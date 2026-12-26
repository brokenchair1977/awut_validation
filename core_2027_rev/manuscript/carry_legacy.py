"""Carry the derivations of the edition of 22 December 2026 into the Supplement.

usage: python3 carry_legacy.py /path/to/AWUT_2027_Source_and_Verification
The canonical source is read, never written.  Every textual change is listed in CHANGES and must match exactly once,
so the list in registers/carried_changes.json is the complete difference between carried and original text
(apart from omitted files, omitted figures and the banner at the head of each chapter).
"""
import hashlib, json, os, re, shutil, sys
SRC = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'carried')
CH = ['02_foundations', '03_engine', '04_psce', '05_sgh_m5', '06_matter', '07_leptons', '08_em', '09_atomic_qed', '10_nuclear_chemistry', '11_gravity', '12_cosmology']
P2 = ['P02_foundations', 'P03_engine', 'P04_psce', 'P05_sgh_m5', 'P06_matter', 'P07_leptons_atomic', 'P08_em', 'P09_nuclear', 'P10_gravity_cosmology', 'P11_effective_shell', 'P13_historical', 'P14_records']
BANNER = {
 '02_foundations': 'The quarter-cycle postulate is now a property of transfer at fixed participation. With the transfer law the terminal condition is a turning point; reaching it depends on the sign and phase of the incoming amplitudes, which are initial data (Core, Corollary~\\ref{C:cor:turn}). ``SPACE as restoring relationship\'\' is an interpretation; no result depends on it.',
 '03_engine': 'M1 is now a theorem for disjoint budgets, and M3 and M4 are one gradient flow (Core, Theorems~\\ref{C:thm:capacity} and~\\ref{C:thm:lock}). The compliance scale and the triad ratio $4/3$ are not used in the Core.',
 '04_psce': 'The two-sided data are now expressed by one invariant, the circulation (Core, Theorem~\\ref{C:thm:closed}). Selection by least return is not derived and is not used in the Core.',
 '05_sgh_m5': 'The normalized stiffness is replaced by unnormalized moments (Core, Equation~\\ref{C:eq:moments}). The isotropic limit is unique only within the stated class of symbols.',
 '06_matter': 'The saddle results are geometric. They do not establish a stable triad, a proton or quarks (Core, Exclusion~\\ref{C:nogo:earnshaw}).',
 '07_leptons': 'The lepton state, its retained depth and the family assignment are hypotheses. No mass is calculated, and the empirical mass relation is not used in the Core.',
 '08_em': 'The Maxwell form combines incidence identities with an assumed quadratic energy; its coupling is free (Core, Proposition~\\ref{C:prop:em}).',
 '09_atomic_qed': 'The atomic results are standard theory with measured inputs. Their agreement with experiment is not evidence for AWUT (Core, Section~\\ref{C:sec:atoms}).',
 '10_nuclear_chemistry': 'The symmetry results hold in any theory with the same symmetry. No binding energy follows.',
 '11_gravity': 'Superseded in three points: the metric map now includes shift; the ratio $k_s$ equals one for isolated static bodies; and linear superposition of the host capacity is excluded at second order (Core, Section~\\ref{C:sec:gravity}).',
 '12_cosmology': 'The pressure-balance law is an empirical correspondence that performs like simple MOND. The projected deflections are model values and not lens data (Core, Section~\\ref{C:sec:cross}).'}
CHANGES = [
 ('08_em', "The task is to show that oriented realized contacts carry exactly the structure of Maxwell's equations and to identify", "The task is to show that oriented realized contacts with a quadratic energy carry the lattice form of Maxwell's equations, and to identify", 'two of the four equations need the assumed energy'),
 ('08_em', r'\begin{proposition}[Maxwell form]\label{prop:maxwell}\status{exact identity on the scaffold}', r'\begin{proposition}[Maxwell form]\label{prop:maxwell}\status{exact for the declared quadratic energy}', 'status qualified'),
 ('05_sgh_m5', r'\begin{theorem}[Isotropic Blue is unique]\label{thm:isotropic}\status{exact identity}', r'\begin{theorem}[Isotropic Blue is unique within the finite-shift class]\label{thm:isotropic}\status{exact identity within the stated class}', 'uniqueness holds for one displacement length and an even positive measure'),
 ('02_foundations', 'The physical content of the reversal is therefore not a bounce off a barrier but a change of branch forced by finite admissibility and conservation together.', 'Under the two-sided transfer law the terminal state is a turning point. That the ledger reaches it is a founding premise; finite admissibility and conservation permit it and do not force it.', 'reaching O_in = 0 depends on initial sign and phase'),
 ('11_gravity', 'The task is to show which parts of Newtonian and relativistic gravity follow exactly from the host realization and the finite ledger, and which require', 'The task is to separate the parts of Newtonian and relativistic gravity that are potential theory on the host from those that require', 'the source law is assumed, so nothing follows from the ledger alone'),
 ('11_gravity', "so AWUT predicts $(1+k_s)/2\\times1.7512''$.", "so this conditional form gives $(1+k_s)/2\\times1.7512''$; the Core fixes $k_s=1$ for isolated static bodies.", 'not a prediction while k_s is free'),
 ('02_foundations', "The author's original drawings of these relations are reproduced in \\cref{fig:sketches}. Panel A shows the Blue/Red interface tied by time; panel B shows bounded regions carrying their own internal weave within the host; panel C shows the three-well proposal of \\cref{ch:matter} in top and side views with routing through the shared axial region; panel D shows the crossing pattern from which the term tartan is taken. The calculated figures in later chapters are redrawn from these originals without changing their meaning.", '', 'refers to an omitted figure'),
 ('06_matter', r"Compare the author's drawing, \cref{fig:sketches}C.}\label{fig:protonmulti}", r'}\label{fig:protonmulti}', 'refers to an omitted figure'),
]
FIG_OMIT = {'34_author_sketches': 'photographs of notebook pages; kept in the archive of the earlier edition'}

def main():
    shutil.rmtree(OUT, ignore_errors=True); os.makedirs(os.path.join(OUT, 'logs')); os.makedirs(os.path.join(OUT, 'figures')); log = []
    done = [0]*len(CHANGES); omitted = []
    for d, names in (('chapters', CH), ('part2', P2), ('chapters', ['A_notation'])):
        for n in names:
            p = os.path.join(SRC, 'manuscript', d, n+'.tex'); raw = open(p, 'rb').read(); s = raw.decode()
            for i, (f, a, b, why) in enumerate(CHANGES):
                if f == n:
                    assert s.count(a) == 1, (f, a[:60], s.count(a)); s = s.replace(a, b); done[i] = 1
            for m in list(re.finditer(r'\\begin\{figure\}.*?\\end\{figure\}\n?', s, re.S)):
                if any(k in m.group() for k in FIG_OMIT): s = s.replace(m.group(), ''); omitted.append(n)
            s = s.replace('generated/logs/', 'carried/logs/').replace('generated/chain', 'carried/chain')
            if n in BANNER: s = re.sub(r'(\\chapter\{[^\n]*\n)', lambda m: m.group(1)+'\\carriednote{'+BANNER[n]+'}\n', s, count=1)
            for f in re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}', s): shutil.copy(os.path.join(SRC, 'figures', 'out', f), os.path.join(OUT, 'figures', f))
            open(os.path.join(OUT, n+'.tex'), 'w').write(s); log.append(dict(file=f'manuscript/{d}/{n}.tex', sha256=hashlib.sha256(raw).hexdigest()))
    assert all(done)
    shutil.copy(os.path.join(SRC, 'common', 'awut.sty'), OUT); g = os.path.join(SRC, 'manuscript', 'generated')
    for f in os.listdir(g):
        if f.startswith('chain_'): shutil.copy(os.path.join(g, f), OUT)
    for f in os.listdir(os.path.join(g, 'logs')): shutil.copy(os.path.join(g, 'logs', f), os.path.join(OUT, 'logs', f))
    json.dump(dict(source_files=log, text_changes=[dict(file=a, old=b, new=c, reason=d) for a, b, c, d in CHANGES], chapter_notes=BANNER, omitted_figures=FIG_OMIT,
                   omitted_chapters=['00_abstract', '01_introduction', '13_tests', '14_conclusion', 'P00_reading', 'P01_reproducibility', 'P12_matrix', 'P15_data', 'B_register']),
              open(os.path.join(HERE, '..', 'registers', 'carried_changes.json'), 'w'), indent=1, ensure_ascii=False)
    print(len(log), 'files carried,', len(CHANGES), 'textual changes, figures omitted from', omitted)

main()

# AWUT 2027 Core: revision proposal, 26 December 2026

A proposed rewrite of the Core of 22 December 2026. **It is not adopted until the author approves it.** The earlier edition is unchanged; its hashes are in `baseline/MANIFEST.json`.

| File | Content |
|---|---|
| `manuscript/AWUT_Core.pdf` | the self-contained paper |
| `manuscript/AWUT_Supplement.pdf` | proofs, convergence, registers, and the carried derivations with their old numbers |
| `docs/REVIEWER_README.md` | where to start if you want to test it |
| `docs/CHANGELOG.md` | what changed and why |
| `docs/OPEN_DEPENDENCIES.md` | what is missing |
| `docs/AUDIT.md`, `docs/FIGURE_AUDIT.md` | what was read, rerun and looked at |
| `docs/TEST_REPORT.md` | tests and numerical accuracy |
| `registers/` | statements, equations, figures, symbols, old-to-new map (CSV and JSON) |
| `code/` | solver, tests, results |

![Two contacts with equal shares and different phase](docs/contact.gif)

*Two contacts with the same shares. Aligned amplitudes transfer completely; a relative phase of 1.2 rad gives a conserved circulation, and the share turns back at the value fixed by equation (4) of the Core. Calculated, dimensionless; it illustrates the equations and is not an observation.*

## Build

```
pip install -r code/requirements.txt
make test                                   # 28 tests, a few seconds
python3 code/fetch_data.py                  # SPARC curves, verified by hash
cd code && python3 run_all.py --sparc data/sparc && cd ..
make core registers supplement              # xelatex, bibtex, TeX Gyre fonts
```
Part B of the Supplement is generated from the earlier archive by `manuscript/carry_legacy.py`; its output is included, so the archive is not needed to build.

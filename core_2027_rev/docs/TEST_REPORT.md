# Test report, 26 December 2026

`make test`: 28 passed. `run_all.py` was repeated after a fresh, hash-checked download of the SPARC files: all result files were byte-identical. `registers/build.py`: 27 statements, 19 equations, 18 figures and 32 earlier statements, consistent.

| Quantity | Result | Reference |
|---|---|---|
| Closed contact: energy + heat - work | 3.2e-10 (largest of six runs) | 0 |
| Closed contact against M1-M4, max difference in R | 1.6e-11 | 0 |
| Circulation drift | 1.5e-11 | 0 |
| Host tensor to metric and back, 500 random cases | 1.6e-15 | 0 |
| Checkerboard stiffness, contrast 9, n = 256 | 3.00048 | 3 |
| Checkerboard stiffness, contrast 100, n = 256 | about 10 % high | 10 |
| Body: integrated stress / energy | 4.9e-9 | 0 |
| Body: inertia / energy - 1 | 1.6e-9 | 0 |
| Weak solver, potential, n = 128 | 3.9e-4, observed order 1.94 | analytic |
| Rotation curve of declared galaxy, n = 128 | 2.2 % | analytic |
| Lens map: convergence from deflection | 6.7 % rms of its spread | self-consistency |
| Critical impact parameter, tensor / scalar | 5.196152 / 5.436564 | 3 sqrt 3 / 2e |
| Mercury, tensor / scalar | 42.98072 / 42.98072 arcsec per century | 42.98 |
| PSR B1913+16 | -2.4020e-12 | -2.402e-12 (general relativity) |

## Negative controls kept in the suite
- lock energy weighted by the pending amplitude: breaks M1-M4
- static lump without cadence: not a body
- linear superposition of host capacity: 14.3 arcsec per century
- energy-minimizing host: stiffness never rises with load
- requests for missing physics: raise an error

## Weakest points
- The declared galaxy and its lens map are limited by the vertical resolution of the thin disk.
- The checkerboard solver is slow to converge at high contrast.
- Bounds on energy counting use one isotope per element and are good to a factor of order one.
- Disk images contain no plasma physics.

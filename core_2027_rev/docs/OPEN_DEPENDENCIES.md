# Open dependencies, in order of leverage

1. **Contact law and energy map (M5).** Decides masses, binding, G and the lock ratio g. Needed: an energy functional for creating, removing and orienting contacts.
2. **Response law.** The moment-by-moment response and the tensor completion are assumed. Needed: a derivation with two tensor polarizations and universal coupling, and an explicit answer to the Weinberg-Witten theorem.
3. **Initial data (M6).** The census map is onto. Needed: a principle that restricts the data, fixed before comparison with abundances.
4. **A native bound state.** The body in the Core uses a declared potential. Needed: a three-centre solution of the contact dynamics, with spectrum and stability.
5. **Quantum structure.** Born rule, spin one half, exclusion, chirality, SU(2) and SU(3), generations.
6. **Purple population.** Abundance, distribution and interactions; follows from 1 and 3 plus a structure calculation.
7. **Memory law.** The time tau and its scale dependence; stationary data cannot fix them.

The solver raises `MissingPhysics` for the value of G, the Purple density and waves in the scalar completion.

## Material mentioned in the revision instructions but not received
The closure-development programs (`awut_closure_*.py` and companions) and the table of 660 projected deflections. If you have them, they can be audited against this version.

## Decisions for the author
- Adopt, amend or reject this proposal. The canonical source is untouched.
- Accept general relativity as an imported completion, or hold the gravity section until the response law is derived.
- Decide which uploaded PDF is canonical: the separate file (218 pages) differs from the one in the archive (217 pages).
- The README at the root of this repository still claims zero-fit masses, a muon anomaly to 0.6 ppb and fixed frequencies, and links to files that are not in the repository. These claims conflict with the earlier Core as well as with this one. It was not edited.

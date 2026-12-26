"""AWUT 2027 Core revision: executable companion.

Modules
-------
engine       contact engine: M1 budget theorem, M3-M4 potential, energetically closed M1-M4
host         contact moments, homogenisation, host tensor <-> metric
body         complete localized body (non-topological soliton): stress, inertia, source
gravity      conditional gravity solver (weak 3D, thin disk, static strong field, rays, orbits)
equivalence  binding-energy tests of the source law against MICROSCOPE
galaxies     SPARC correspondence (development data; not a prediction)
atoms        hydrogen effective-shell correspondences (measured inputs)

Everything here is conditional on declared inputs.  Physics that AWUT does not yet supply raises
`MissingPhysics`; it is never replaced by a default.
"""

class MissingPhysics(NotImplementedError):
    """Raised when a request needs a law or datum that AWUT does not yet provide."""

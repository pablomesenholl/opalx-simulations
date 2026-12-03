# Baseline periodic DBA optics

From the `dba-lattice/` directory, run:

```bash
"$HOME/semester-project/opalx-simulations/.venv/bin/python" analytic_periodic_optics/make_figure.py
```

The default maximum sampling step is 1 mm; use `--step-mm 0.5` to refine it.
Every element boundary is included exactly once. Regeneration replaces only
the outputs in this directory, without modifying reference or benchmark files.

- `dba_periodic_optics.pdf`: embedded-font vector figure, about 90 mm wide,
  showing a scale-correct cell schematic, periodic beta functions and dispersion.
- `dba_periodic_optics.png`: 300 dpi preview.
- `dba_periodic_optics.csv`: position, beta/alpha/gamma in both planes, horizontal
  dispersion and its slope. Beta and dispersion have units of metres, alpha and
  dispersion slope are dimensionless, and Twiss gamma has units of inverse metres.
  Twiss gamma is distinct from the reference particle's Lorentz factor.
- `provenance.json`: reference hashes, assumptions, periodicity and tune-integral
  checks, grid-refinement comparison, versions and output hashes.

The baseline spec and archived machine are read from `../for_benchmarking/`.
The unmodified `machine.element_map()` supplies every complete and partial
hard-edge map. Entrance Twiss forms are reconstructed from the stable transverse
cell-map blocks. Transport uses `T(s)=R(s)T(0)R(s)^T` for the Twiss form
`T=[[beta,-alpha],[-alpha,gamma]]`. This is a unit-determinant optical form,
not a beam covariance with an arbitrarily assigned emittance.

Periodic dispersion solves `(I-Rcell)D0=Mcell[:2,5]`, where the sixth coordinate
is eta, equal to relative momentum deviation to first order. Propagation is
`D(s)=R(s)D0+M(s)[:2,5]`, retaining dipole forcing. The second component equals
the dispersion slope in this linear, paraxial coordinate convention. The model
has horizontal dispersion, so this DBA fixture is not achromatic.

Checks require positive beta, periodic beta/alpha/gamma and both dispersion
components, agreement with the archived map and dispersion, correct element
ordering/lengths/boundaries, and recovery of both full ring tunes from
`6/(2*pi) * integral(ds/beta)`. Simpson integration is performed separately
within each element, and also checked at half grid resolution. The archive has
no explicit Twiss table: the archived entrance comparison reconstructs Twiss
from its stored cell matrix rather than claiming a separately saved beta target.

The figure uses blue for beta_x, orange for beta_y and green for D_x. Schematic
block heights are illustrative; longitudinal lengths are to scale. There is no
plot title, particle distribution, RMS beam-size curve or OPALX execution.
These are the baseline zero-current linear optics, not a demonstration of
nonlinear or collective stability. The original independent references remain
unchanged.

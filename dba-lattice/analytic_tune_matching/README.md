# Analytic DBA tune-matching parameter space

From `dba-lattice/`, regenerate the single-column figure and numerical scan with:

```bash
"$HOME/semester-project/opalx-simulations/.venv/bin/python" analytic_tune_matching/make_figure.py
```

The default grid has 301 samples on each axis (90,601 combinations). Use
`--points 601` for a finer grid. The script overwrites only its own generated
files in this directory. It starts no OPALX jobs and modifies no reference files.

- `dba_tune_matching.pdf`: vector figure with embedded fonts, at approximately
  90 mm width for a column in a two-column article.
- `dba_tune_matching.png`: 300 dpi preview.
- `tune_scan.npz`: compressed numeric arrays; axes are `g_m2` and
  `drift_length_m`. Tune/stability arrays have shape `(g index, drift index)`.
- `tune_scan.csv.gz`: the same sampled tunes and stability flags as a compressed
  flat table; unstable-plane tunes are missing (NaN), never invented.
- `verification.json`: source/output hashes, versions, reference checks, grid
  stability, optimizer solution and actual contour-polyline intersection errors.

The code imports the reviewed independent `machine.py`, `optimize.py` and
`cell.json` from `../for_benchmarking/inputs/`. It uses the reference element-map
function and caches each element's dependence on its single free parameter,
then composes the cell maps across the grid. Twenty-five grid combinations are
cross-checked with the full, unmodified machine generator. Full tunes retain
the reference's signed cell phase, multiplied by six. They are not folded
principal eigenphases.

Only the common drift length and the quadrupole coefficients `kx=-g, ky=g`
change. The independently computed match comes from `tune_design()`. Baseline
and matched maps/tunes are checked against the archived machines. The plotted
contours' actual straight-line segments are intersected and compared with the
optimizer; evaluating the full reference at that intersection must reproduce
both target tunes to within 1e-6. The plotted interpolation is not the definition
of the matching solution.

The white plot background carries no tune colour map. Blue/solid denotes
nu_x=0.800 and orange/dashed denotes nu_y=1.700. An open circle marks the baseline
and a filled diamond the independent match. Light grey is used only if unstable
cell-optics samples occur. The full sampled rectangle is always retained.

This is a zero-current, linear, hard-edge theoretical illustration, not evidence
about space-charge effects, nonlinear stability or OPALX numerical accuracy.
Parameter-grid sampling cannot exclude arbitrarily small unsampled regions.
Other valid tune-matched designs are not ruled out by this local reference.

Load the scan for further analysis:

```python
import numpy as np
import pandas as pd

scan = np.load("analytic_tune_matching/tune_scan.npz")
table = pd.read_csv("analytic_tune_matching/tune_scan.csv.gz")
```

# Analytic matched FODO optics for the report

From the FODO-no-spacecharge-1cell directory, run:

```bash
"$HOME/semester-project/opalx-simulations/.venv/bin/python" analytic_optics/make_figures.py
```

The script reuses the archived independent model in
`../for_benchmarking/inputs/fodo_analysis.py` and its input deck. It checks source
hashes, agreement with the archived analytic envelope, covariance closure and
emittance conservation. It reads no `.stat` or HDF5 simulation data, and runs no
OPALX jobs. Repeating the command replaces these generated figures and data.

- `analytic_envelopes.pdf`: matched transverse RMS sizes, with an aligned schematic
  of the QF–D1–QD–D2 cell. QF/QD denote horizontal focusing/defocusing. Each element
  is 0.5 m long; the schematic quadrupole heights have no physical scale.
- `analytic_correlations.pdf`: signed Pearson correlations of transverse position
  and momentum. The model computes these in position/slope coordinates; multiplying
  slope by the constant positive reference momentum factor leaves them unchanged.
- `analytic_emittances.pdf`: constant normalized RMS emittances. The nominal model
  gives approximately 0.194991 and 0.287575 mm mrad in x and y. It uses
  epsilon_n = beta_gamma * sqrt(det(Sigma)) in the paraxial, fixed-energy model;
  it does not claim an exact identity between finite-particle momentum/slope estimators.

All figures use blue for x and orange for y, embedded vector fonts, axis units and
no titles. Vertical dotted guides mark element boundaries. The PDFs describe the
nominal matched reference, without finite-particle noise or numerical tracking errors.
`analytic_curves.csv` saves the plotted values in SI units; `provenance.json` records
model assumptions and input/output hashes. Keep the surrounding reference layout
when moving or rerunning this directory.

# OPALX simulation references

Independent analytic models, OPALX inputs and reference studies for FODO cells,
DBA closed orbits and proton-ring tune matching.

## Setup

For the Python analyses and figures:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install numpy scipy pandas matplotlib h5py
```

Python-only analytic scripts do not launch OPALX. Simulation/calibration commands
need the pinned OPALX executable or Docker image specified by their run manifests.

## Benchmark references

| Study | Reference package |
| --- | --- |
| Precise and vague proton FODO | [FODO-no-spacecharge-1cell/for_benchmarking](FODO-no-spacecharge-1cell/for_benchmarking/README.md) |
| Electron DBA closed orbit | [dba-cof-1/for_benchmarking](dba-cof-1/for_benchmarking/README.md) |
| Proton DBA tune matching | [dba-lattice/for_benchmarking](dba-lattice/for_benchmarking/README.md) |

Each package contains source inputs, analytic scripts, source hashes and calibration
summaries. Reproduce a calibration in a new runs directory; do not overwrite the
archived inputs. The FODO calibration imports the sibling evaluator checkout as
described in its README. Frozen reports and selected native calibration outputs are
also included in the [evaluator baseline](https://github.com/pablomesenholl/evaluator/tree/main/baselines/official-20261124).
Local full calibration batches remain ignored; regenerate them with the supplied
scripts and pinned image. Acceptance limits are empirical or prescribed checks,
not universal physical constants.

## Report figures

```bash
.venv/bin/python FODO-no-spacecharge-1cell/analytic_optics/make_figures.py
.venv/bin/python dba-lattice/analytic_tune_matching/make_figure.py
.venv/bin/python dba-lattice/analytic_periodic_optics/make_figure.py
.venv/bin/python dba-lattice/TeX/make_figures_report.py
```

Scripts save vector PDFs beside their code; the optics and tune-matching directories
also contain numerical data, provenance and verification details. The original
[dba-lattice model note](dba-lattice/TeX/main.pdf) covers the Hamiltonian and broader
KV/space-charge work. The zero-current benchmark uses only its relevant sections.
The DBA fixtures are non-achromatic; preserve the stated particle, momentum and
tune-branch conventions when comparing them.

## Tests

```bash
.venv/bin/python -m unittest discover -s dba-lattice/tests -v
.venv/bin/python -m unittest discover -s dba-cof-1/analysis -v
.venv/bin/python -m unittest discover -s dba-lattice/tune-shift-ring/analysis -p 'test_kv*.py' -v
```

Other directories retain separate drift and space-charge studies. Generated OPALX
particle/statistics files, Python environments and temporary builds are ignored.

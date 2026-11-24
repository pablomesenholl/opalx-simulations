# Zero-current 2.5 MeV proton DBA lattice reference

`inputs/` contains the baseline cell, machine generator, optimizer and bare proton COF deck. `baseline/` contains the baseline machine, worked matched cell and machine, and the prepared matched COF input. The independent optics command repeats the two-knob match and regenerates both six-dimensional machines. They include element placements and maps, ring symplecticity, geometric closure, periodic dispersion and full tunes. The baseline tunes are about (0.770108, 1.689536). The worked matched design has common drift length 1.03917705 m and quadrupole strength 2.81364536 m⁻², giving (0.800, 1.700). The scorer can accept other valid matched designs.

The two numerical runs start with the existing proton DOP853 100 ps step and scaled finite differences. The baseline input is byte-for-byte the study deck. The matched input changes all affected placements, the drift lengths and the quadrupole strengths together. Both keep the proton momentum, apertures and hard-edge model. The archived `historical/bare-reference.json` provides baseline closure and fractional modes.

Analysis retains component closure, solver convergence, native stability, native full tunes, differences from each corresponding analytic machine and the OPALX diagnostic. Matching requires both full tunes within 0.001. A missing native full tune gives an incomplete verification. The electron COF study has separate beam and coordinate conventions.

## Run locally

Run these commands from this `for_benchmarking` directory using the parent `opalx-simulations/.venv`.

```bash
py="$HOME/semester-project/opalx-simulations/.venv/bin/python"
"$py" analytic.py regenerated-optics
"$py" calibrate.py prepare runs/first
```

Inspect the prepared `case.in` files and `batch.json`. The following commands execute the simulations and analyze their results.

```bash
"$py" calibrate.py run runs/first --case baseline
"$py" calibrate.py run runs/first
"$py" calibrate.py analyze runs/first
```

The common driver in the reference repository root runs the locally pinned serial OPALX Docker image with a single process, one thread and networking disabled. Only the individual case execution directory is mounted. No model call or Magnus submission is involved. Keep the repository layout when moving the package. Each case retains its input, invocation, console log, exit status and simulator output. Completed executions are skipped on resume. A failed or interrupted case stays available for inspection. Use a fresh batch name for a retry. Analysis requires all cases and writes a fresh `report.json`; a nonzero analysis exit indicates missing evidence, a failed check or a report that already exists.

`sources.json` identifies each original file by path and SHA-256 and records whether its bytes match the reviewed Git revision. Historical local files have their own content hashes. The preparation command verifies the copies before writing any decks. Only the independent-reference operator needs this package.

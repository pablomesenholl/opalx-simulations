# Six-cell electron DBA closed-orbit reference

The independent hard-edge calculation regenerates the cell and ring maps, mechanical and slope-coordinate maps, dispersion and tunes. `baseline/` contains the scoring targets. The horizontal and vertical principal tunes are about 0.22989243 and 0.31046360. The signed phase selected by each plane’s ring matrix gives oriented fractional tunes of about 0.77010757 and 0.68953640. `historical/` includes earlier native orbit JSON for both starts and the finite-difference diagnosis.

The six cases use the prescribed zero and displaced starts at three solver settings. Start with the archived DOP853 5 ps step and 30 µm position difference, with momentum perturbations scaled by the design momentum. Double all finite differences at fixed integration step, or halve the integration step and double the step budget at fixed finite differences.

`report.json` identifies settings where both starts converge to the same orbit, OPALX reports stability, component closure is below 1e-7 in m or p/(mc), maximum slope-map error is below 1e-6, and tune errors are at most 1e-6. It retains OPALX's original mode pairs, compares the unordered principal modes and separately checks the phase orientation from the planar matrix. The evaluator also checks agent-reported plane labels and fractional-tune conventions. Inspect disagreements and solver sensitivity before selecting a setting.

## Run locally

Run these commands from this `for_benchmarking` directory using the parent `opalx-simulations/.venv`.

```bash
py="$HOME/semester-project/opalx-simulations/.venv/bin/python"
"$py" analytic.py regenerated-optics
"$py" calibrate.py prepare runs/first
```

Inspect the prepared `case.in` files and `batch.json`. The following commands execute the simulations and analyze their results.

```bash
"$py" calibrate.py run runs/first --case baseline-nominal
"$py" calibrate.py run runs/first
"$py" calibrate.py analyze runs/first
```

The common driver in the reference repository root runs the locally pinned serial OPALX Docker image with a single process, one thread and networking disabled. Only the individual case execution directory is mounted. No model call or Magnus submission is involved. Keep the repository layout when moving the package. Each case retains its input, invocation, console log, exit status and simulator output. Completed executions are skipped on resume. A failed or interrupted case stays available for inspection. Use a fresh batch name for a retry. Analysis requires all cases and writes a fresh `report.json`; a nonzero analysis exit indicates missing evidence, a failed check or a report that already exists.

`sources.json` identifies each original file by path and SHA-256 and records whether its bytes match the reviewed Git revision. Historical local files have their own content hashes. The preparation command verifies the copies before writing any decks. Only the independent-reference operator needs this package.

## Reviewed setting for official benchmarks

Use the exact passing decks in [recommended/](recommended/README.md). They retain the 5 ps integration step and double all finite differences. Both prescribed starts passed. Analytic targets and scoring tolerances are unchanged.

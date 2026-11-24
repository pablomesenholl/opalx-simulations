# Single-cell FODO reference for precise and vague scoring

`analytic-optics.json` contains the 1,001-point exact envelope, entrance covariance in position and slope, signed correlations, normalized RMS momentum widths, normalized emittances in metres and phase advances. The optics command regenerates these from the archived deck and thick-lens matrices. The raw SDDS statistics, HDF5 snapshots and validation report in `historical/` are one previous 10,000-particle observation.

The shared tracking calibration runs 30 cases at 10,000 particles. There are 19 fitting seeds (1101–1119), 10 holdout seeds (2101–2110) and one control (3101) with the horizontal entrance correlation reversed. Precise and vague FODO use this same tracking evidence. The vague prompt still leaves the particle count open.

For each fitting seed, the analysis takes the largest of the two plane-wise envelope RMS errors and the two absolute relative exit-size errors. It also takes the largest of the two peak normalized emittance drifts. The maximum for each metric across the fitting seeds gives its candidate upper limit. The report compares the candidate limits and the current scoring limits on the holdout seeds. It also reports the control outcome and an exact binomial 95% confidence interval for joint holdout acceptance. The calibration check succeeds when all 10 holdout cases pass the candidate limits and the control fails them. Even 10 passes out of 10 give a two-sided 95% lower bound of about 69%. If the holdout results lead to revised limits, fresh holdout seeds are needed to confirm them.

The evidence covers statistics-based emittance, the 10,000-particle distribution and the tested output cadence. The vague matching widths, correlation signs and analytic curve have deterministic targets.

## Run locally

Run these commands from this `for_benchmarking` directory using the parent `opalx-simulations/.venv`. The `PYTHONPATH` line gives FODO calibration access to the sibling evaluator checkout.

```bash
py="$HOME/semester-project/opalx-simulations/.venv/bin/python"
export PYTHONPATH="$HOME/semester-project/evaluator${PYTHONPATH:+:$PYTHONPATH}"
"$py" analytic.py runs-optics.json
"$py" calibrate.py prepare runs/fodo-10000
```

- The `py` assignment selects the Python executable in `opalx-simulations/.venv`. It lets the scripts use the installed scientific packages directly from WSL.
- The `PYTHONPATH` export puts the evaluator checkout first on Python's import path, preserving any existing entries. `calibrate.py` uses it to import the evaluator's scoring functions and locate its bundled profiles.
- `analytic.py runs-optics.json` regenerates the deterministic matched optics from the archived input. It writes a new JSON file in the current directory for inspection or comparison with `analytic-optics.json`. This export is optional for calibration. Analysis recomputes the optics itself.
- `calibrate.py prepare runs/fodo-10000` creates a new batch with 30 input decks and a `batch.json` manifest that records the pinned image and input and code hashes. OPALX starts during the separate `run` step. If you prepared a batch with an older script, choose a fresh directory for the updated batch.

Inspect the prepared `case.in` files and `batch.json`. The next commands run the 30 simulations sequentially and analyze the results. To run a single case first, add `--case n10000-fit-1101` to the run command.

```bash
"$py" calibrate.py run runs/fodo-10000
"$py" calibrate.py analyze runs/fodo-10000
```

The common driver in the reference repository root runs the locally pinned serial OPALX Docker image with a single process, one thread and networking disabled. Only the individual case execution directory is mounted. No model call or Magnus submission is involved. Keep the repository layout when moving the package. Each case retains its input, invocation, console log, exit status and simulator output. Completed executions are skipped on resume. A failed or interrupted case stays available for inspection. Use a fresh batch name for a retry. Analysis requires all cases and writes a fresh `report.json`; a nonzero analysis exit indicates missing evidence, a failed check or a report that already exists.

`sources.json` identifies each original file by path and SHA-256 and records whether its bytes match the reviewed Git revision. Historical local files have their own content hashes. The preparation command verifies the copies before writing any decks. Only the independent-reference operator needs this package.

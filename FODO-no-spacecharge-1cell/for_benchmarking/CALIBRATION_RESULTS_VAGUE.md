# Vague FODO calibration results

Vague FODO shares the precise benchmark's 30-run tracking calibration at 10,000 particles. The current 3% envelope and 0.5% peak normalized emittance limits passed all 10 holdouts and rejected the reversed-correlation control. The tighter candidates passed 9 of 10 because one holdout reached 0.167% peak emittance drift against the 0.151% candidate. [Precise FODO tracking results](CALIBRATION_RESULTS_PRECISE.md) · [Batch report](runs/fodo-10000/report.json)

Vague FODO also asks the agent to derive the matched entrance distribution and the analytic envelope. Its deterministic targets use transverse RMS momenta of 0.0003489225 and 0.0004237380 in p/(mc), with signed correlations of +0.829278 and −0.734451 in x and y. The independent optics export contains the full sampled envelope. [Analytic targets](analytic-optics.json)

**Scoring takeaway.** Retain the shared tracking limits and the existing checks for the agent's analytic derivation. The vague prompt allows the agent to choose its particle count. The tracking calibration establishes evidence at 10,000 particles and the tested output cadence. The deterministic targets apply to the specified matched beam.

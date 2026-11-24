# Precise FODO calibration results

The 30 single-cell tracking jobs completed on 24 November 2026 with 10,000 particles per run. The batch used 19 fitting seeds, 10 independent holdouts and one deliberately mismatched control. The deterministic hard-edge model supplies the matched envelope. [Batch report](runs/fodo-10000/report.json) · [Batch manifest](runs/fodo-10000/batch.json)

| Tracking check | Current limit | Candidate from fitting seeds | Worst holdout |
| --- | ---: | ---: | ---: |
| Envelope RMS or relative exit-size error, worst plane | 3.00% | 2.887% | 2.497% |
| Peak normalized emittance drift, worst plane | 0.50% | 0.151% | 0.167% |

The current limits passed all 10 holdouts. The candidate limits passed 9 of 10 because seed 2109 reached 0.167% peak horizontal emittance drift. That single exceedance accounts for the batch report's overall failure flag. Reversing the horizontal entrance correlation in the control produced 42.61% horizontal envelope RMS error, so both sets of limits rejected it on the envelope check.

**Scoring takeaway.** Keep the current 3% envelope and 0.5% emittance limits for now. These results cover statistics-based emittance at the tested output cadence. Ten successful holdouts still give a two-sided exact 95% lower confidence bound of about 69% on joint acceptance.

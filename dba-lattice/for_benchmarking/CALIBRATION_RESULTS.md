# DBA lattice calibration results

Both 2.5 MeV proton closed-orbit jobs passed on 24 November 2026. OPALX reported convergence, stable transverse optics and both native full tunes for the baseline and matched rings. Both runs used DOP853 with a 100 ps step. [Batch report](runs/first/report.json) · [Batch manifest](runs/first/batch.json)

| Lattice | Native full Qx | Native full Qy | Largest difference from analytic tunes |
| --- | ---: | ---: | ---: |
| Baseline | 0.7701075688 | 1.6895363968 | 3.6 × 10⁻¹⁰ |
| Matched | 0.7999999994 | 1.6999999998 | 6.1 × 10⁻¹⁰ |

Across both runs, the largest position closure residual was 1.76 × 10⁻¹³ m and the largest momentum closure residual was 3.24 × 10⁻¹⁶ in p/(mc). The matched example used common drifts of 1.03917705 m and a quadrupole focusing magnitude of 2.81364536 m⁻². [Matched machine](baseline/matched-machine.json)

**Scoring takeaway.** The matched case verifies that the specified full tunes of (0.800, 1.700) are attainable on the pinned build. Keep the benchmark's ±0.001 tolerance per plane. The smaller differences above describe these reference runs at one solver setting. Other designs can pass when they meet the benchmark's tune, geometry and stability requirements.

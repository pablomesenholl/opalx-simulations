# DBA closed-orbit calibration results

Six electron closed-orbit jobs completed on 24 November 2026. Each solver setting used the prescribed nominal and displaced starts. All six converged. Two settings passed every check for both starts. [Batch report](runs/first/report.json) · [Batch manifest](runs/first/batch.json)

| DOP853 setting | Nominal start | Displaced start | Worst slope-map error |
| --- | --- | --- | ---: |
| Original 5 ps step, 30 µm position perturbation | Unstable, one native tune missing | Pass | 1.10 × 10⁻⁸ |
| 5 ps step, doubled finite differences (60 µm position perturbation) | Pass | Pass | 2.21 × 10⁻⁸ |
| 2.5 ps step, original finite differences, doubled step budget | Pass | Pass | 1.42 × 10⁻⁸ |

The original nominal orbit closed to within 3.01 × 10⁻¹³ m in position and 5.96 × 10⁻¹¹ in p/(mc). Its largest eigenvalue modulus exceeded unity by 1.23 × 10⁻⁸, just beyond OPALX's 1 × 10⁻⁸ numerical stability band. Changing the finite differences or integration step brought the numerical map inside that band. Both passing settings gave the same orbit from both starts within the scoring limits. Their native principal tune errors were below 1.5 × 10⁻⁹.

**Scoring takeaway.** Both modified settings are valid numerical references for the pinned build. Use the doubled finite differences as the reference example if keeping the original 5 ps step. Retain the component closure and same-orbit limits of 1 × 10⁻⁷, the slope-map limit of 1 × 10⁻⁶ and the tune tolerance of 1 × 10⁻⁶. The analytic oriented fractional tunes are approximately (0.77010757, 0.68953640). [Analytic tune conventions](baseline/tunes.json)

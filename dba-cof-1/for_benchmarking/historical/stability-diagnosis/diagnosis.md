# DBA COF stability investigation

The original run completed. Both seeds converged to a closed orbit; only the
nominal seed failed the benchmark's spectral stability requirement. The
displaced seed passed all three acceptance criteria.

## Observed results

| Quantity | Original nominal | Original displaced |
|---|---:|---:|
| COF converged | true | true |
| Maximum absolute closure residual | 5.959e-11 | 4.127e-11 |
| Maximum slope-matrix error against analytic reference | 8.445e-9 | 1.101e-8 |
| Largest eigenvalue magnitude minus 1 | 1.2342682e-8 | 6.982446e-9 |
| OPALX classification | UNSTABLE | STABLE |

Closure residuals mix metres (position) and p/(mc) (momentum), as in the
benchmark; each component meets its applicable acceptance bound. The matrix
acceptance bound is 1e-6. Detailed comparisons are in baseline-comparison.json.

## Exact failure mechanism

OPALX's `src/Algorithms/LinearMapEigenAnalysis.h` sets `modulusTolerance=1e-8`.
The implementation in `LinearMapEigenAnalysis.cpp` labels a matrix UNSTABLE
if any eigenvalue has modulus greater than `1 + modulusTolerance`.
`CofCmd.cpp` uses that default without an input override. The benchmark runner
requires the literal classification STABLE, in addition to checking map error
and closure. Thus the nominal case fails solely on the classification.

The nominal horizontal 2x2 block has determinant 1.0000000246853642. For its
complex conjugate eigenvalues, the modulus is the square root of this
determinant: 1.000000012342682. The corresponding analytic block has determinant
1 to floating-point precision and trace 0.2520075043823962 (well inside the
stable interval -2 to 2). The vertical analytic trace is -0.7416626724038338.
The nominal computed horizontal eigenphase differs from the analytic phase
by only 1.414e-9 turns.

This supports a numerically sensitive stability classification caused by the
small non-unit determinant of the estimated map, rather than evidence that
the analytic lattice is physically unstable. It does not establish which
individual floating-point or tracking operation supplies the error.

The map is estimated using centered finite differences of tracked one-turn
returns, `(F(u+h)-F(u-h))/(2*h)`. This combines finite-amplitude truncation
error with tracking and roundoff errors amplified by division by h. A tight
spectral threshold need not be satisfied merely because entrywise map and
orbit-closure tolerances are satisfied.

## Comparison with packaged passing run

The original nominal input and packaged nominal input have the same SHA-256:
`36f7bf6a836f3f2bf0833be87d741de2e4aa6b11dca50d5d8b98f738174a9e50`.
The regenerated analytic matrix differs from the packaged reference by at
most 1.78e-15 per entry. The historical nominal eigenvalue excess was
5.126e-10, comfortably inside the threshold.

The executable differs: the historical run used a macOS OpenMP executable
at revision c2f6aa0910fe8492182dc68ce78daf62c69159c3; the user's executable
reports revision fe8970ffbed764a2e99df897c36b10d1fd057406, GNU 13.3.0, Debug,
and the Serial backend. Between those recorded revisions, the source files
for ClosedOrbitSolver, OneTurnMap, ExternalFieldRayTracker, and
LinearMapEigenAnalysis have no differences; CofCmd changes only a loop
variable from a copy to a const reference. Other code and build differences
were not isolated. The build/platform difference is a plausible contributor
to the numerical difference, not a demonstrated individual cause.

The nominal elapsed time was 497 seconds and displaced elapsed time was
1215 seconds. Debug settings are consistent with the long runtime; no
controlled build-performance comparison was performed.

## Controlled diagnostic

`fd-double/cof.in` keeps the original nominal seed, lattice, integrator,
DT=5 ps, and acceptance thresholds, changing only FDSTEP to
`{6e-5,0.029414206598249892,6e-5,0.029414206598249892}`.
It runs the same executable with one OpenMP thread and retains its complete
output in `fd-double/run.log` and `fd-double/closed-orbit.json`.
The original run's files and benchmark acceptance criteria are preserved.

### Diagnostic result

The doubled-FDSTEP nominal run completed successfully and passed every
original benchmark criterion:

| Quantity | Doubled FDSTEP nominal |
|---|---:|
| COF converged | true |
| Stability | STABLE |
| Maximum eigenvalue magnitude minus 1 | 6.0612e-10 |
| Horizontal eigenvalue magnitude minus 1 | 1.36194e-10 |
| Horizontal determinant minus 1 | 2.72387e-10 |
| Maximum slope-matrix error | 1.89932e-8 (limit 1e-6) |
| Maximum absolute closure residual | 5.95878e-11 (limit 1e-7) |
| Relative energy drift | 2.67232e-15 |

The nominal orbit and its closure residual are unchanged. Altering the
derivative displacement alone reduces the spurious horizontal determinant
excess by about a factor of 91. This demonstrates finite-difference
sensitivity of the reported instability on this executable; it is not a
failure of the closed-orbit solve. The total entrywise map error increases
slightly, as expected when trading tracking-noise sensitivity against
finite-amplitude truncation error, but remains over 50 times below the
benchmark limit.

### Recommendation and limits

For a tested nominal workaround on this build, use the doubled FDSTEP values
shown above. Keep DT and the spectral tolerance unchanged. This investigation
tested that change for the nominal seed only; it does not claim a newly
validated two-seed benchmark at the changed step size. The original displaced
seed already passed at the original step size.

A systematic FDSTEP/DT scan would be the appropriate next step before
changing the distributed benchmark or OPALX's stability policy. A binary
STABLE/UNSTABLE decision at 1e-8 is sensitive to map errors of the observed
size. Report that numerical uncertainty rather than interpreting this tiny
excess alone as physical instability. This investigation does not isolate
roundoff from integration/field-boundary errors or prove long-term nonlinear
stability. No source change, tolerance relaxation, or overwrite of the
original benchmark was performed.

# Reviewed electron COF numerical settings

Use these two independent reference decks for the pinned OPALX image. They are exact copies of the passing double-fd calibration cases. Run each in its own directory because both write closed-orbit.json. The historical inputs and calibration batch remain unchanged.

DOP853, DT = 5e-12 s, MAXSTEPS = 20000, MAXPATH = 35 m.
FDSTEP = {6e-5, 0.029414206598249892, 6e-5, 0.029414206598249892}.
SCALES = {1, 490.23677597553325, 1, 490.23677597553325}.
Coordinate order: x, px/(mc), y, py/(mc).

Both starts converged and were natively stable. Worst slope-map error was 2.22e-8, comfortably below the 1e-6 scoring limit. The alternative half-dt cases also passed. There is no unique ideal numerical setting; these settings are a demonstrated reliable example.

The analytic ring map and oriented fractional tunes remain the physics targets. Numerical convergence, closure, native stability and native tune evidence are also required. Agent runs may use different numerical settings that satisfy the same scoring checks. Do not copy these independent references into agent sandboxes.

See ../CALIBRATION_RESULTS.md and ../runs/first/report.json.

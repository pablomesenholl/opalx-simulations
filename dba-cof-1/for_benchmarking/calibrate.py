"""Evaluate COF solver sensitivity for both prescribed electron starting orbits."""
import numpy as np
from analytic import ROOT, tune_branches
from generate_analytic import P
from reference_calibration import campaign, change, digest, load

SETTINGS = ("baseline", "double-fd", "half-dt")


def cases():
    template = (ROOT / "inputs/cof.in").read_text()
    result = {}
    for setting in SETTINGS:
        deck = template
        if setting == "double-fd":
            deck = change(deck, "FDSTEP={3e-05,0.014707103299124946,3e-05,0.014707103299124946}",
                          "FDSTEP={6e-05,0.029414206598249892,6e-05,0.029414206598249892}")
        elif setting == "half-dt":
            deck = change(deck, "DT=4.9999999999999997e-12, MAXSTEPS=20000", "DT=2.5e-12, MAXSTEPS=40000")
        result[setting + "-nominal"] = deck
        result[setting + "-displaced"] = change(deck, "X=0, PX=0, Y=0, PY=0,", "X=0.0001, PX=0.001, Y=0.0001, PY=0.001,")
    return result


def inspect(path, target):
    orbit = load(path)
    scale = np.array([1, P, 1, P])
    matrix = np.array(orbit["matrix"]) * scale[None, :] / scale[:, None]
    expected, oriented = tune_branches(target)
    # OPALX mode listing can exchange order. The planar map fixes the x/y assignment and orientation.
    native = [m.get("tune") for m in orbit["fractional_modes"]]
    native_error = None
    if len(native) == 2 and all(isinstance(q, (int, float)) and 0 <= q < 1 for q in native):
        native_error = float(np.max(np.abs(np.sort([min(q, 1-q) for q in native])-np.sort(expected))))
    trace = [np.trace(matrix[i:i+2, i:i+2])/2 for i in (0, 2)]
    oriented_error = None
    if all(abs(t) < 1 for t in trace):
        _, measured = tune_branches(matrix)
        oriented_error = float(np.max(abs(measured-oriented)))
    error = float(np.max(abs(matrix-target)))
    residual = np.asarray(orbit["residual"])
    coordinates = np.asarray(orbit["coordinates"])
    if residual.shape != (4,) or coordinates.shape != (4,):
        raise ValueError(f"Invalid 4D orbit in {path}")
    passed = (orbit["converged"] is True and orbit["stability"] == "STABLE" and
              np.max(abs(residual)) < 1e-7 and error < 1e-6 and native_error is not None and
              native_error <= 1e-6 and oriented_error is not None and oriented_error <= 1e-6)
    return {"passed": bool(passed), "native_sha256": digest(path), "coordinates": coordinates.tolist(),
            "residual": residual.tolist(), "converged": orbit["converged"], "stability": orbit["stability"],
            "native_fractional_modes": orbit["fractional_modes"], "max_native_folded_tune_error": native_error,
            "max_map_oriented_tune_error": oriented_error, "max_slope_map_error": error}


def analyze(batch):
    target = np.loadtxt(ROOT / "baseline/ring-slope-map.txt")[:4, :4]
    rows = {}
    for setting in SETTINGS:
        pair = {case: inspect(batch / f"{setting}-{case}/execution/closed-orbit.json", target)
                for case in ("nominal", "displaced")}
        delta = np.asarray(pair["nominal"]["coordinates"])-pair["displaced"]["coordinates"]
        rows[setting] = {**pair, "difference_between_starts": delta.tolist(),
                         "passed": bool(all(row["passed"] for row in pair.values()) and max(abs(delta)) < 1e-7)}
    suitable = [key for key, row in rows.items() if row["passed"]]
    return {"passed": bool(suitable), "settings_passing_both_starts": suitable, "settings": rows}


if __name__ == "__main__":
    campaign(ROOT, cases, analyze)

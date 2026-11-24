"""Check native COF full tunes for the baseline and matched proton lattices."""
import re
import numpy as np
from analytic import ROOT, machines
from reference_calibration import campaign, change, digest, load


def element_line(line, old, new):
    # Keep the checked-in aperture, bend and field conventions. Update physical placements for every element.
    fields = [
        ("L", old["length_m"], new["length_m"]),
        ("X", old["entry_X_Z_theta"][0], new["entry_X_Z_theta"][0]),
        ("Z", old["entry_X_Z_theta"][1], new["entry_X_Z_theta"][1]),
        ("THETA", old["entry_X_Z_theta"][2], new["entry_X_Z_theta"][2]),
    ]
    if old["type"] == "quadrupole":
        fields.append(("K1", old["kx_m2"], new["kx_m2"]))
    for key, original, replacement in fields:
        pattern = rf"\b{key}=([-+0-9.eE]+)(?=[,;])"
        matches = re.findall(pattern, line)
        if len(matches) != 1 or not np.isclose(float(matches[0]), original, rtol=0, atol=2e-13):
            raise ValueError(f"Baseline deck disagrees with {old['name']} {key}")
        line = re.sub(pattern, f"{key}={replacement:.17g}", line)
    return line


def cases():
    template = (ROOT / "inputs/bare-cof.in").read_text()
    (_, _, base), (_, _, matched) = machines()
    deck = template
    for old, new in zip(base["elements"], matched["elements"], strict=True):
        line, = re.findall(rf"^{old['name']}:.*;$", template, re.M)
        deck = change(deck, line, element_line(line, old, new))
    return {"baseline": template, "matched": deck}


def inspect(path, target):
    orbit = load(path)
    full = orbit.get("full_tunes")
    delta = None
    if isinstance(full, dict) and all(isinstance(full.get(p), (int, float)) for p in ("horizontal", "vertical")):
        delta = (np.array([full["horizontal"], full["vertical"]])-target).tolist()
    residual = orbit["residual"]
    if len(residual) != 4 or not np.all(np.isfinite(residual)):
        raise ValueError(f"Invalid COF residuals in {path}")
    passed = (orbit["converged"] is True and orbit["stability"] == "STABLE" and
              max(map(abs, residual)) < 1e-7 and delta is not None and max(map(abs, delta)) <= .001)
    return {"status": "incomplete" if delta is None else ("pass" if passed else "fail"),
            "native_sha256": digest(path), "converged": orbit["converged"], "stability": orbit["stability"],
            "residual": residual, "native_full_tunes": full, "native_diagnostic": orbit.get("full_tunes_diagnostic"),
            "analytic_full_tunes": target, "native_minus_analytic": delta}


def analyze(batch):
    rows = {name: inspect(batch / name / "execution/bare-cof.json", model["full_tunes"])
            for name, _, model in machines()}
    return {"passed": all(row["status"] == "pass" for row in rows.values()), "machines": rows}


if __name__ == "__main__":
    campaign(ROOT, cases, analyze)

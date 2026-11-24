"""Regenerate the independent six-cell hard-edge electron maps and tunes."""
import argparse
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1]))
sys.path.insert(0, str(ROOT / "inputs"))
from reference_calibration import load, save, verify_sources
from generate_analytic import generate


def tune_branches(matrix):
    blocks = [matrix[:2, :2], matrix[2:4, 2:4]]
    principal = np.arccos([np.trace(block)/2 for block in blocks]) / (2*np.pi)
    return principal, np.where([block[0, 1] >= 0 for block in blocks], principal, 1-principal)


def export(output):
    verify_sources(ROOT)
    output.mkdir(parents=True, exist_ok=False)
    summary = generate(output)
    for key, value in load(ROOT / "baseline/summary.json").items():
        if isinstance(value, (int, float)):
            np.testing.assert_allclose(summary[key], value, rtol=1e-12, atol=1e-13)
    for name in ("cell-slope-map.txt", "ring-slope-map.txt", "ring-mechanical-map.txt"):
        np.testing.assert_allclose(np.loadtxt(output / name), np.loadtxt(ROOT / "baseline" / name),
                                   rtol=1e-12, atol=1e-13)
    principal, oriented = tune_branches(np.loadtxt(output / "ring-slope-map.txt"))
    save(output / "tunes.json", {"principal_xy": principal.tolist(), "oriented_fractional_xy": oriented.tolist()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Fresh directory")
    export(parser.parse_args().output)

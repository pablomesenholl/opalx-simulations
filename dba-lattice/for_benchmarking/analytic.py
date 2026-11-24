"""Regenerate baseline and tune-matched zero-current proton machines."""
import argparse
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1]))
sys.path.insert(0, str(ROOT / "inputs"))
from reference_calibration import load, save, verify_sources
from machine import generate
from optimize import tune_design


def machines():
    spec = load(ROOT / "inputs/cell.json")
    matched = tune_design(spec, [.8, 1.7])
    for name, cell, archive in (("baseline", spec, "machine.json"), ("matched", matched, "matched-machine.json")):
        result = generate(cell)
        expected = load(ROOT / "baseline" / archive)
        for key in ("circumference_m", "cell_map_6d", "ring_map_6d", "full_tunes",
                    "periodic_dispersion_m_and_slope", "total_bend_rad", "position_closure_m", "symplectic_error"):
            np.testing.assert_allclose(result[key], expected[key], rtol=1e-10, atol=1e-12)
        for el, ref in zip(result["elements"], expected["elements"], strict=True):
            if el["name"] != ref["name"]:
                raise ValueError("Regenerated ring element order differs from the archive")
            for key in ("length_m", "kx_m2", "entry_X_Z_theta", "exit_X_Z_theta", "map_6d"):
                np.testing.assert_allclose(el[key], ref[key], rtol=1e-10, atol=1e-12)
        yield name, cell, result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Fresh directory")
    output = parser.parse_args().output
    verify_sources(ROOT)
    output.mkdir(parents=True, exist_ok=False)
    for name, cell, result in machines():
        save(output / (name + "-cell.json"), cell)
        save(output / (name + "-machine.json"), result)

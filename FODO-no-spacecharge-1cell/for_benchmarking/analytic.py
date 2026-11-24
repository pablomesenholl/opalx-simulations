"""Export exact thick-lens matched optics for the one-cell proton FODO."""
import argparse
from pathlib import Path
import re
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1]))
sys.path.insert(0, str(ROOT / "inputs"))
from reference_calibration import save, verify_sources
from fodo_analysis import analytic_matched_model, transfer_matrix_to_s


def optics():
    deck = re.sub(r"//[^\n]*", "", (ROOT / "inputs/fodo.in").read_text())
    params = {}
    for name in ("LQ", "LD", "k1", "sigma_x", "sigma_y", "Edes"):
        values = re.findall(rf"\bREAL\s+{name}\s*=\s*([^;]+);", deck)
        if len(values) != 1:
            raise ValueError(f"Missing or ambiguous {name}")
        params[name] = float(values[0])
    model = analytic_matched_model(params, 1001)
    rest_GeV = 0.93827208816
    bg = np.sqrt((1 + params["Edes"] / rest_GeV)**2 - 1)
    result = {"inputs": params, "proton_rest_energy_GeV": rest_GeV,
              "curve_s_sigma_x_sigma_y_m": np.column_stack(
                  [model["s"], model["sigma_x"], model["sigma_y"]]).tolist(),
              "entrance_s_rho_x_rho_y": np.column_stack(
                  [model["s"], model["corr_x"], model["corr_y"]])[:2].tolist()}
    for p in "xy":
        b, a, g, emit, mu = [model[f"{key}_{p}"] for key in ("beta0", "alpha0", "gamma0", "emit", "mu")]
        cov = emit * np.array([[b, -a], [-a, g]])
        matrix = transfer_matrix_to_s(model["s"][-1], params, p)
        np.testing.assert_allclose(matrix @ cov @ matrix.T, cov, rtol=1e-12, atol=1e-20)
        result[p] = {"covariance_position_m_and_slope": cov.tolist(), "sigma_p_over_mc": bg*np.sqrt(cov[1, 1]),
                     "rho": model[f"corr_{p}"][0], "normalized_emittance_m": bg*emit,
                     "phase_advance_deg": np.degrees(mu)}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Fresh JSON file")
    args = parser.parse_args()
    verify_sources(ROOT)
    save(args.output, optics())

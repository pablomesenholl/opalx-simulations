"""Publication plots of the independent, matched, zero-space-charge FODO optics.

Run with opalx-simulations/.venv/bin/python analytic_optics/make_figures.py
from the FODO-no-spacecharge-1cell directory. No simulation outputs are read.
"""

import hashlib
import json
import os
from pathlib import Path
import re
import sys

os.environ.setdefault("MPLCONFIGDIR", "/tmp/fodo-analytic-optics-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MultipleLocator
import numpy as np

OUTPUT = Path(__file__).resolve().parent
REFERENCE = OUTPUT.parent / "for_benchmarking"
sys.path.insert(0, str(REFERENCE / "inputs"))
from fodo_analysis import analytic_matched_model, transfer_matrix_to_s

COLORS = {"x": "#0072B2", "y": "#E69F00"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_model():
    """Use the archived model/deck and check against the independent export."""
    sources = json.loads((REFERENCE / "sources.json").read_text())
    for name in ("inputs/fodo.in", "inputs/fodo_analysis.py"):
        if digest(REFERENCE / name) != sources["files"][name]["sha256"]:
            raise ValueError(f"Independent reference source hash changed: {name}")
    deck = re.sub(r"//[^\n]*", "", (REFERENCE / "inputs/fodo.in").read_text())
    params = {}
    for name in ("LQ", "LD", "k1", "sigma_x", "sigma_y", "Edes"):
        values = re.findall(rf"\bREAL\s+{name}\s*=\s*([^;]+);", deck)
        if len(values) != 1:
            raise ValueError(f"Missing or ambiguous reference parameter: {name}")
        params[name] = float(values[0])
    model = analytic_matched_model(params, 1001)
    archived = json.loads((REFERENCE / "analytic-optics.json").read_text())
    rest_GeV = archived["proton_rest_energy_GeV"]
    beta_gamma = np.sqrt((1 + params["Edes"] / rest_GeV)**2 - 1)
    curve = np.column_stack([model["s"], model["sigma_x"], model["sigma_y"]])
    np.testing.assert_allclose(curve, archived["curve_s_sigma_x_sigma_y_m"], rtol=1e-12, atol=1e-15)
    for plane in "xy":
        beta, alpha, gamma, emit = [model[f"{key}_{plane}"]
                                    for key in ("beta0", "alpha0", "gamma0", "emit")]
        sigma0 = emit * np.array([[beta, -alpha], [-alpha, gamma]])
        for s in np.linspace(0, model["s"][-1], 17):
            matrix = transfer_matrix_to_s(float(s), params, plane)
            covariance = matrix @ sigma0 @ matrix.T
            np.testing.assert_allclose(np.linalg.det(matrix), 1, rtol=1e-12, atol=1e-14)
            np.testing.assert_allclose(np.sqrt(np.linalg.det(covariance)), emit, rtol=1e-12, atol=1e-20)
        np.testing.assert_allclose(covariance, sigma0, rtol=1e-12, atol=1e-20)
        model[f"emit_n_{plane}"] = np.full_like(model["s"], beta_gamma * emit)
        np.testing.assert_allclose(model[f"emit_n_{plane}"][0],
                                   archived[plane]["normalized_emittance_m"], rtol=1e-12)
        np.testing.assert_allclose(model[f"corr_{plane}"][0], archived[plane]["rho"], rtol=1e-12)
    return params, model, beta_gamma


def style():
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["DejaVu Serif"],
        "mathtext.fontset": "dejavuserif", "font.size": 10,
        "axes.labelsize": 11, "axes.linewidth": 0.7,
        "legend.fontsize": 10, "legend.frameon": False,
        "xtick.labelsize": 10, "ytick.labelsize": 10,
        "lines.linewidth": 1.8, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def axes(params, schematic=False):
    length = 2 * (params["LQ"] + params["LD"])
    if schematic:
        fig, (lattice, ax) = plt.subplots(
            2, 1, sharex=True, figsize=(6.4, 4.25), layout="constrained",
            gridspec_kw={"height_ratios": [0.55, 3.2], "hspace": 0.04})
        lattice.set(ylim=(-0.6, 0.8))
        lattice.axis("off")
        lattice.plot([0, length], [0, 0], color="0.35", lw=0.9, zorder=1)
        q, d = params["LQ"], params["LD"]
        for left, label in ((0, "QF"), (q + d, "QD")):
            lattice.add_patch(Rectangle((left, -0.45), q, 0.9,
                                        facecolor="0.95", edgecolor="0.3", lw=0.7, zorder=2))
            lattice.text(left + q / 2, 0, label, ha="center", va="center", fontsize=9)
        for left, right, label in ((q, q + d, "D1"), (2*q + d, length, "D2")):
            lattice.text((left + right) / 2, 0.38, label, ha="center", va="center", fontsize=9)
    else:
        fig, ax = plt.subplots(figsize=(6.4, 3.6), layout="constrained")
    ax.set_xlim(0, length)
    ax.set_xlabel(r"Path length $s$ [m]")
    ax.xaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_minor_locator(MultipleLocator(0.1))
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", length=4, width=0.7)
    ax.grid(axis="y", color="0.90", linewidth=0.55)
    for boundary in (params["LQ"], params["LQ"] + params["LD"], 2*params["LQ"] + params["LD"]):
        ax.axvline(boundary, color="0.78", ls=":", lw=0.7, zorder=0)
    return fig, ax


def save(fig, name):
    path = OUTPUT / (name + ".pdf")
    fig.savefig(path, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(path)


def make_figures(params, model):
    s = model["s"]
    fig, ax = axes(params, schematic=True)
    for plane in "xy":
        ax.plot(s, 1e3*model[f"sigma_{plane}"], color=COLORS[plane], label=rf"$\sigma_{plane}$")
    ax.set_ylabel("RMS beam size [mm]")
    ax.margins(y=0.12)
    ax.legend(loc="upper right", ncols=2)
    save(fig, "analytic_envelopes")

    fig, ax = axes(params)
    for plane in "xy":
        ax.plot(s, model[f"corr_{plane}"], color=COLORS[plane], label=rf"$\rho_{{{plane},p_{plane}}}$")
    ax.set_ylabel("Signed correlation coefficient")
    ax.set_ylim(-1, 1)
    ax.axhline(0, color="0.65", lw=0.7, zorder=0)
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.02), borderaxespad=0, ncols=2)
    save(fig, "analytic_correlations")

    fig, ax = axes(params)
    for plane in "xy":
        ax.plot(s, 1e6*model[f"emit_n_{plane}"], color=COLORS[plane],
                label=rf"$\varepsilon_{{n,{plane}}}$")
    ax.set_ylabel(r"Normalized RMS emittance [mm$\,$mrad]")
    ax.set_ylim(0, 1.28e6*max(model["emit_n_x"][0], model["emit_n_y"][0]))
    ax.legend(loc="lower right", ncols=2)
    save(fig, "analytic_emittances")


def main():
    params, model, beta_gamma = load_model()
    style()
    make_figures(params, model)
    data = np.column_stack([model["s"], model["sigma_x"], model["sigma_y"],
                            model["corr_x"], model["corr_y"], model["emit_n_x"], model["emit_n_y"]])
    np.savetxt(OUTPUT / "analytic_curves.csv", data, delimiter=",", comments="",
               header="s_m,sigma_x_m,sigma_y_m,rho_x_px,rho_y_py,emit_n_x_m,emit_n_y_m")
    files = [Path(__file__).resolve(), REFERENCE / "sources.json", REFERENCE / "inputs/fodo.in",
             REFERENCE / "inputs/fodo_analysis.py", REFERENCE / "analytic-optics.json"]
    provenance = {
        "model": "Independent hard-edge thick-lens periodic FODO; linear, uncoupled, fixed-energy; no space charge.",
        "inputs": params, "beta_gamma": float(beta_gamma), "points": len(model["s"]),
        "correlation_convention": "Covariance in (q,q'); p_q/(mc) = beta_gamma*q' in this paraxial reference, so signed correlations agree.",
        "emittance_convention": "epsilon_n = beta_gamma*sqrt(det(Sigma_q_qprime)); conserved exactly in the specified linear reference.",
        "source_sha256": {str(path.relative_to(OUTPUT.parent)): digest(path) for path in files},
        "matplotlib_version": matplotlib.__version__, "numpy_version": np.__version__,
        "pdf_sha256": {path.name: digest(path) for path in sorted(OUTPUT.glob("analytic_*.pdf"))},
    }
    (OUTPUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    main()

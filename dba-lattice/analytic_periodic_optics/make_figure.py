"""Plot baseline periodic DBA beta functions and horizontal dispersion.

From dba-lattice, run ../.venv/bin/python analytic_periodic_optics/make_figure.py.
Uses the independent quadratic Hamiltonian maps; no beam distribution or OPALX.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dba-periodic-optics-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MultipleLocator, MaxNLocator
import numpy as np
import scipy
from scipy.integrate import simpson

OUTPUT = Path(__file__).resolve().parent
REFERENCE = OUTPUT.parent / "for_benchmarking"
sys.path.insert(0, str(REFERENCE / "inputs"))
from machine import element_map, generate

COLORS = {"x": "#0072B2", "y": "#E69F00", "dispersion": "#009E73"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def periodic_twiss(matrix):
    """Return the Twiss form [[beta,-alpha],[-alpha,gamma]], not a covariance.

    No emittance is assigned. The phase sign is chosen to make beta positive,
    consistently with the reference machine generator.
    """
    cosine = np.trace(matrix) / 2
    if abs(cosine) >= 1:
        raise ValueError("Transversely unstable cell")
    sine = np.copysign(np.sqrt(1-cosine*cosine), matrix[0, 1])
    beta = matrix[0, 1] / sine
    alpha = (matrix[0, 0] - matrix[1, 1]) / (2*sine)
    gamma = -matrix[1, 0] / sine
    if beta <= 0 or gamma <= 0:
        raise ValueError("Nonpositive periodic Twiss beta or gamma")
    result = np.array([[beta, -alpha], [-alpha, gamma]])
    np.testing.assert_allclose(np.linalg.det(result), 1, rtol=1e-12, atol=1e-14)
    return result


def load_reference():
    sources = json.loads((REFERENCE / "sources.json").read_text())
    for name in ("inputs/machine.py", "inputs/cell.json", "baseline/machine.json"):
        if digest(REFERENCE / name) != sources["files"][name]["sha256"]:
            raise ValueError(f"Independent source hash changed: {name}")
    spec = json.loads((REFERENCE / "inputs/cell.json").read_text())
    archived = json.loads((REFERENCE / "baseline/machine.json").read_text())
    machine = generate(spec)
    for key in ("cell_map_6d", "ring_map_6d", "full_tunes", "gamma0",
                "circumference_m", "periodic_dispersion_m_and_slope"):
        np.testing.assert_allclose(machine[key], archived[key], rtol=1e-12, atol=1e-13)
    for source, actual, expected in zip(spec["elements"], machine["elements"], archived["elements"]):
        if expected["name"] != "C1_" + source["name"]:
            raise ValueError("Baseline element ordering differs from archive")
        for key in ("length_m", "s_start_m", "map_6d"):
            np.testing.assert_allclose(actual[key], expected[key], rtol=1e-12, atol=1e-13)
    cell = np.asarray(machine["cell_map_6d"])
    twiss = [periodic_twiss(cell[start:start+2, start:start+2]) for start in (0, 2)]
    archived_cell = np.asarray(archived["cell_map_6d"])
    for start, form in zip((0, 2), twiss):
        np.testing.assert_allclose(form, periodic_twiss(archived_cell[start:start+2, start:start+2]),
                                   rtol=1e-12, atol=1e-13)
    dispersion = np.linalg.solve(np.eye(2) - cell[:2, :2], cell[:2, 5])
    np.testing.assert_allclose(dispersion, archived["periodic_dispersion_m_and_slope"], rtol=1e-12, atol=1e-13)
    return spec, machine, archived, twiss, dispersion


def evaluate(matrix, twiss, dispersion):
    """Propagate Twiss forms and the full eta-dependent dispersion column."""
    values = []
    for start, form in zip((0, 2), twiss):
        r = matrix[start:start+2, start:start+2]
        transported = r @ form @ r.T
        np.testing.assert_allclose(np.linalg.det(transported), 1, rtol=1e-11, atol=1e-13)
        values.extend([transported[0, 0], -transported[0, 1], transported[1, 1]])
    # eta equals dp/p0 to first order; px/p0 equals x' in this linear model.
    # The second term is essential: dipole dispersion is inhomogeneous.
    values.extend(matrix[:2, :2] @ dispersion + matrix[:2, 5])
    return values


def calculate(spec, machine, twiss, dispersion, max_step):
    """Sample partial maps on separate element grids, retaining every boundary."""
    prefix = np.eye(6)
    offset, rows = 0.0, []
    boundaries, tune_integrals, coarse_integrals = [0.0], np.zeros(2), np.zeros(2)
    gamma = machine["gamma0"]
    for index, element in enumerate(spec["elements"]):
        length = element["length_m"]
        # Multiples of four allow both fine and half-resolution Simpson checks.
        intervals = 4 * max(1, int(np.ceil(length / max_step / 4)))
        local_s = np.linspace(0, length, intervals+1)
        local = []
        for distance in local_s:
            partial = np.eye(6) if distance == 0 else element_map({**element, "length_m": float(distance)}, gamma)
            local.append([offset + distance, *evaluate(partial @ prefix, twiss, dispersion)])
        local = np.asarray(local)
        for plane, column in enumerate((1, 4)):
            tune_integrals[plane] += simpson(1/local[:, column], x=local_s)
            coarse_integrals[plane] += simpson(1/local[::2, column], x=local_s[::2])
        rows.extend(local if index == 0 else local[1:])
        prefix = element_map(element, gamma) @ prefix
        offset += length
        boundaries.append(offset)
    rows = np.asarray(rows)
    boundaries = np.asarray(boundaries)
    np.testing.assert_allclose(prefix, machine["cell_map_6d"], rtol=1e-12, atol=1e-13)
    if not np.all(rows[:, [1, 4]] > 0):
        raise ValueError("Nonpositive beta function")
    np.testing.assert_allclose(rows[-1, 1:], rows[0, 1:], rtol=1e-11, atol=1e-12)
    tunes = spec["cells"] * tune_integrals / (2*np.pi)
    coarse_tunes = spec["cells"] * coarse_integrals / (2*np.pi)
    np.testing.assert_allclose(tunes, machine["full_tunes"], rtol=0, atol=1e-9)
    np.testing.assert_allclose(tunes, coarse_tunes, rtol=0, atol=1e-8)
    if not np.all(np.diff(rows[:, 0]) > 0):
        raise ValueError("Longitudinal grid contains duplicate or unordered positions")
    for boundary, element in zip(boundaries[:-1], machine["elements"][:len(spec["elements"])]):
        np.testing.assert_allclose(boundary, element["s_start_m"], rtol=0, atol=1e-13)
    for source, archived in zip(spec["elements"], machine["elements"]):
        if archived["name"] != "C1_" + source["name"]:
            raise ValueError("Cell/archived element ordering differs")
        np.testing.assert_allclose(source["length_m"], archived["length_m"], rtol=0, atol=1e-14)
    for boundary in boundaries:
        if not np.any(rows[:, 0] == boundary):
            raise ValueError("Grid omits an element boundary")
    np.testing.assert_allclose(boundaries[-1] * spec["cells"], machine["circumference_m"], rtol=1e-13)
    return rows, boundaries, tunes, coarse_tunes


def figure(spec, rows, boundaries):
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["DejaVu Serif"],
        "mathtext.fontset": "dejavuserif", "font.size": 10,
        "axes.labelsize": 11, "axes.linewidth": 0.7,
        "legend.fontsize": 9, "legend.frameon": False,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "lines.linewidth": 1.8, "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig, (lattice, beta, dispersion) = plt.subplots(
        3, 1, sharex=True, figsize=(3.55, 4.65), layout="constrained",
        gridspec_kw={"height_ratios": [0.43, 2.1, 1.45], "hspace": 0.06})
    lattice.set(ylim=(-0.6, 0.8), xlim=(0, boundaries[-1]))
    lattice.axis("off")
    lattice.plot([0, boundaries[-1]], [0, 0], color="0.35", lw=0.9, zorder=1)
    for element, left in zip(spec["elements"], boundaries[:-1]):
        length, kind = element["length_m"], element["type"]
        if kind != "drift":
            height = 0.65 if kind == "sector_bend" else 0.9
            lattice.add_patch(Rectangle((left, -height/2), length, height,
                                        facecolor="0.83" if kind == "sector_bend" else "0.95",
                                        edgecolor="0.3", lw=0.7, zorder=2))
            y = 0
        else:
            y = 0.38
        lattice.text(left + length/2, y, element["name"], ha="center", va="center", fontsize=9)
    s = rows[:, 0]
    beta.plot(s, rows[:, 1], color=COLORS["x"], label=r"$\beta_x$")
    beta.plot(s, rows[:, 4], color=COLORS["y"], label=r"$\beta_y$")
    beta.set_ylabel("Beta function [m]")
    beta.set_ylim(0, 1.12*np.max(rows[:, [1, 4]]))
    beta.legend(loc="lower right", bbox_to_anchor=(1, 1.01), borderaxespad=0, ncols=2)
    dispersion.plot(s, rows[:, 7], color=COLORS["dispersion"])
    dispersion.set_ylabel(r"$D_x$ [m]")
    dispersion.set_xlabel(r"Path length $s$ [m]")
    dispersion.margins(y=0.15)
    for ax in (beta, dispersion):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(direction="out", length=4, width=0.7)
        ax.grid(axis="y", color="0.90", lw=0.55)
        ax.xaxis.set_major_locator(MultipleLocator(1))
        ax.xaxis.set_minor_locator(MultipleLocator(0.2))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        for boundary in boundaries[1:-1]:
            ax.axvline(boundary, color="0.78", ls=":", lw=0.7, zorder=0)
    return fig


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step-mm", type=float, default=1.0, help="Maximum longitudinal grid spacing in mm (default: 1)")
    args = parser.parse_args(argv)
    if not np.isfinite(args.step_mm) or not 0 < args.step_mm <= 5:
        parser.error("Use a positive maximum grid step no greater than 5 mm")
    spec, machine, archived, twiss, dispersion = load_reference()
    rows, boundaries, tunes, coarse_tunes = calculate(spec, machine, twiss, dispersion, args.step_mm*1e-3)
    fig = figure(spec, rows, boundaries)
    for extension in ("pdf", "png"):
        fig.savefig(OUTPUT / ("dba_periodic_optics." + extension), dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    np.savetxt(OUTPUT / "dba_periodic_optics.csv", rows, delimiter=",", comments="",
               header="s_m,beta_x_m,alpha_x,gamma_x_per_m,beta_y_m,alpha_y,gamma_y_per_m,D_x_m,D_x_prime")
    source_paths = [Path(__file__).resolve(), REFERENCE / "sources.json", REFERENCE / "inputs/machine.py",
                    REFERENCE / "inputs/cell.json", REFERENCE / "baseline/machine.json"]
    provenance = {
        "model": "Independent baseline six-cell 2.5 MeV proton ring; quadratic canonical Hamiltonian; exact linear hard-edge maps; zero current; no RF, fringe fields, nonlinearities or OPALX calculation.",
        "coordinate_order": spec["canonical_coordinates"],
        "dispersion_convention": "D=d(x)/d(eta), Dprime=d(px/p0)/d(eta); eta=dp/p0 to first order. Propagation includes M[:2,5].",
        "twiss_convention": "Periodic Twiss forms R*T0*R.T in on-momentum (x,px/p0) and (y,py/p0); no emittance or distribution assigned.",
        "archived_twiss_check": "Archive contains maps, not explicit Twiss values; entrance Twiss reconstructed from its cell-map blocks and compared with regenerated maps.",
        "element_names": [element["name"] for element in spec["elements"]],
        "element_lengths_m": [element["length_m"] for element in spec["elements"]],
        "element_boundaries_m": boundaries.tolist(), "points": len(rows),
        "maximum_grid_spacing_m": float(np.max(np.diff(rows[:, 0]))),
        "entrance_beta_alpha_gamma_xy": [[form[0,0], -form[0,1], form[1,1]] for form in twiss],
        "minimum_beta_xy_m": np.min(rows[:, [1,4]], axis=0).tolist(),
        "entrance_dispersion_m_and_slope": dispersion.tolist(),
        "exit_minus_entrance_twiss_and_dispersion": (rows[-1,1:] - rows[0,1:]).tolist(),
        "archived_full_tunes": archived["full_tunes"], "inverse_beta_integral_full_tunes": tunes.tolist(),
        "integral_minus_archived_tunes": (tunes-np.asarray(archived["full_tunes"])).tolist(),
        "fine_minus_half_resolution_integral_tunes": (tunes-coarse_tunes).tolist(),
        "source_sha256": {str(path.relative_to(OUTPUT.parent)): digest(path) for path in source_paths},
        "versions": {"numpy": np.__version__, "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "output_sha256": {name: digest(OUTPUT / name) for name in
                          ("dba_periodic_optics.pdf", "dba_periodic_optics.png", "dba_periodic_optics.csv")},
    }
    (OUTPUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps({key: provenance[key] for key in ("points", "minimum_beta_xy_m", "entrance_dispersion_m_and_slope",
                      "inverse_beta_integral_full_tunes", "integral_minus_archived_tunes",
                      "exit_minus_entrance_twiss_and_dispersion")}, indent=2))


if __name__ == "__main__":
    main()

"""Plot the independent zero-current DBA tune-matching parameter space.

From dba-lattice, run:
  ../.venv/bin/python analytic_tune_matching/make_figure.py
No OPALX jobs or changes to the reference implementation are made.
"""

import argparse
import copy
import hashlib
import json
import os
from pathlib import Path
import sys

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dba-analytic-tune-matching-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
import numpy as np
import scipy

OUTPUT = Path(__file__).resolve().parent
REFERENCE = OUTPUT.parent / "for_benchmarking"
sys.path.insert(0, str(REFERENCE / "inputs"))
from machine import element_map, generate
from optimize import tune_design

LD_BOUNDS = (0.95, 1.10)
G_BOUNDS = (2.70, 3.00)
TARGET = np.array([0.800, 1.700])
COLORS = ("#0072B2", "#E69F00")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parameters(spec):
    drifts = [el["length_m"] for el in spec["elements"] if el["type"] == "drift"]
    quads = [el for el in spec["elements"] if el["type"] == "quadrupole"]
    if len(drifts) != 2 or drifts[0] != drifts[1] or len(quads) != 1:
        raise ValueError("Expected two equal drifts and one quadrupole per cell")
    if quads[0]["kx_m2"] != -quads[0]["ky_m2"]:
        raise ValueError("Expected quadrupole kx=-g, ky=g")
    return np.array([drifts[0], quads[0]["ky_m2"]])


def candidate(spec, ld, strength):
    result = copy.deepcopy(spec)
    for el in result["elements"]:
        if el["type"] == "drift":
            el["length_m"] = float(ld)
        elif el["type"] == "quadrupole":
            el["kx_m2"], el["ky_m2"] = -float(strength), float(strength)
    return result


def reference_cases():
    sources = json.loads((REFERENCE / "sources.json").read_text())
    for name in ("inputs/machine.py", "inputs/optimize.py", "inputs/cell.json",
                 "baseline/machine.json", "baseline/matched-cell.json", "baseline/matched-machine.json"):
        if digest(REFERENCE / name) != sources["files"][name]["sha256"]:
            raise ValueError(f"Independent reference source changed: {name}")
    baseline = json.loads((REFERENCE / "inputs/cell.json").read_text())
    matched = tune_design(baseline, TARGET)
    machines = {}
    for name, spec, archive in (("baseline", baseline, "machine.json"),
                                ("matched", matched, "matched-machine.json")):
        machine = generate(spec)
        expected = json.loads((REFERENCE / "baseline" / archive).read_text())
        for key in ("full_tunes", "cell_map_6d", "ring_map_6d", "circumference_m",
                    "position_closure_m", "symplectic_error"):
            np.testing.assert_allclose(machine[key], expected[key], rtol=1e-10, atol=1e-12)
        machines[name] = machine
    archived_match = json.loads((REFERENCE / "baseline/matched-cell.json").read_text())
    np.testing.assert_allclose(parameters(matched), parameters(archived_match), rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(machines["matched"]["full_tunes"], TARGET, rtol=0, atol=1e-10)
    ld, strength = parameters(matched)
    if not (LD_BOUNDS[0] <= ld <= LD_BOUNDS[1] and G_BOUNDS[0] <= strength <= G_BOUNDS[1]):
        raise ValueError("Independent matching solution is outside benchmark bounds")
    return baseline, matched, machines


def scan(spec, gamma, points):
    """Compose cached reference element maps on a broadcast parameter grid.

    The phase extraction is the same as machine.generate: select cell phase
    in (0,2*pi) using M12, then multiply by six. Do not fold ring eigenphases.
    Axes are [g index, drift index]; all other element coefficients stay fixed.
    """
    ld = np.linspace(*LD_BOUNDS, points)
    strength = np.linspace(*G_BOUNDS, points)
    cell = np.broadcast_to(np.eye(6), (points, points, 6, 6)).copy()
    for el in spec["elements"]:
        if el["type"] == "drift":
            maps = np.stack([element_map({**el, "length_m": float(value)}, gamma) for value in ld])[None]
        elif el["type"] == "quadrupole":
            maps = np.stack([element_map({**el, "kx_m2": -float(value), "ky_m2": float(value)}, gamma)
                             for value in strength])[:, None]
        else:
            maps = element_map(el, gamma)
        cell = maps @ cell
    half_trace = np.stack([(cell[..., start, start] + cell[..., start+1, start+1]) / 2
                           for start in (0, 2)], axis=-1)
    stable_planes = np.abs(half_trace) < 1
    # Clipping only makes arccos defined on unstable samples; those tunes are NaN.
    phase = np.arccos(np.clip(half_trace, -1, 1))
    m12 = np.stack([cell[..., 0, 1], cell[..., 2, 3]], axis=-1)
    phase = np.where(m12 < 0, 2*np.pi - phase, phase)
    tunes = np.where(stable_planes, spec["cells"]*phase/(2*np.pi), np.nan)
    stable = stable_planes.all(axis=-1)
    # Check the accelerated grid calculation against the unmodified generator.
    discrepancy = 0.0
    for j in np.linspace(0, points-1, 5, dtype=int):
        for i in np.linspace(0, points-1, 5, dtype=int):
            if stable[j, i]:
                expected = generate(candidate(spec, ld[i], strength[j]))["full_tunes"]
                np.testing.assert_allclose(tunes[j, i], expected, rtol=0, atol=1e-12)
                discrepancy = max(discrepancy, float(np.max(np.abs(tunes[j, i] - expected))))
            else:
                try:
                    generate(candidate(spec, ld[i], strength[j]))
                except ValueError as exc:
                    if "unstable" not in str(exc).lower():
                        raise
                else:
                    raise ValueError("Grid/reference stability classification disagrees")
    return ld, strength, tunes, stable, stable_planes, half_trace, discrepancy


def contour_intersections(first, second):
    """Find intersections of the actual straight segments plotted by contour()."""
    def cross(a, b):
        return a[..., 0]*b[..., 1] - a[..., 1]*b[..., 0]
    found = []
    for a in first:
        for b in second:
            p, r = a[:-1, None, :], np.diff(a, axis=0)[:, None, :]
            q, s = b[None, :-1, :], np.diff(b, axis=0)[None, :, :]
            denominator = cross(r, s)
            with np.errstate(divide="ignore", invalid="ignore"):
                t, u = cross(q-p, s)/denominator, cross(q-p, r)/denominator
            valid = (np.abs(denominator) > 1e-20) & (t >= 0) & (t <= 1) & (u >= 0) & (u <= 1)
            found.extend((p + t[..., None]*r)[valid])
    return np.unique(np.round(np.asarray(found).reshape(-1, 2), 13), axis=0)


def figure(ld, strength, tunes, stable, baseline, matched):
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["DejaVu Serif"],
        "mathtext.fontset": "dejavuserif", "font.size": 10,
        "axes.labelsize": 11, "axes.linewidth": 0.7,
        "legend.fontsize": 9, "legend.frameon": False,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "lines.linewidth": 1.8, "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    # Designed at a typical single-column width in a two-column article.
    fig, ax = plt.subplots(figsize=(3.55, 3.40), layout="constrained")
    if not stable.all():
        ax.contourf(ld, strength, (~stable).astype(float), levels=[0.5, 1.5], colors=["0.92"], zorder=0)
    contours = []
    for plane, linestyle in enumerate(("solid", "dashed")):
        values = np.ma.masked_where(~stable, tunes[..., plane])
        if not (values.min() < TARGET[plane] < values.max()):
            raise ValueError("Target tune contour is outside the sampled stable tune range")
        contours.append(ax.contour(ld, strength, values, levels=[TARGET[plane]],
                                   colors=[COLORS[plane]], linestyles=[linestyle], linewidths=1.8, zorder=2))
    baseline_xy, matched_xy = parameters(baseline), parameters(matched)
    ax.plot(*baseline_xy, marker="o", ms=6, mfc="white", mec="black", mew=1.1, ls="none", zorder=5)
    ax.plot(*matched_xy, marker="D", ms=5, mfc="black", mec="black", ls="none", zorder=6)
    handles = [
        Line2D([], [], color=COLORS[0], lw=1.8, label=r"$\nu_x=0.800$"),
        Line2D([], [], marker="o", ms=5.5, mfc="white", mec="black", ls="none", label="Baseline"),
        Line2D([], [], color=COLORS[1], lw=1.8, ls="--", label=r"$\nu_y=1.700$"),
        Line2D([], [], marker="D", ms=5, color="black", ls="none", label="Matched"),
    ]
    if not stable.all():
        handles.append(Patch(facecolor="0.92", edgecolor="none", label="Unstable cell"))
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.02),
              borderaxespad=0, ncols=2, handlelength=1.7, columnspacing=1.2, labelspacing=0.5)
    ax.set(xlim=LD_BOUNDS, ylim=G_BOUNDS,
           xlabel=r"Common drift length $L_D$ [m]", ylabel=r"Quadrupole magnitude $g$ [m$^{-2}$]")
    ax.xaxis.set_major_locator(MultipleLocator(0.05))
    ax.xaxis.set_minor_locator(MultipleLocator(0.01))
    ax.yaxis.set_major_locator(MultipleLocator(0.10))
    ax.yaxis.set_minor_locator(MultipleLocator(0.02))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", length=4, width=0.7)
    ax.grid(color="0.90", linewidth=0.55, zorder=0)
    intersection = contour_intersections(contours[0].allsegs[0], contours[1].allsegs[0])
    return fig, intersection


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", type=int, default=301, help="Samples per parameter axis (default: 301)")
    args = parser.parse_args(argv)
    if args.points < 51:
        parser.error("Use at least 51 points per axis for a resolved contour plot")
    baseline, matched, machines = reference_cases()
    ld, strength, tunes, stable, stable_planes, half_trace, discrepancy = scan(
        baseline, machines["baseline"]["gamma0"], args.points)
    fig, intersections = figure(ld, strength, tunes, stable, baseline, matched)
    if len(intersections) != 1:
        raise ValueError(f"Expected one target-contour intersection, found {len(intersections)}")
    intersection = intersections[0]
    steps = np.array([ld[1]-ld[0], strength[1]-strength[0]])
    delta = intersection - parameters(matched)
    if np.any(np.abs(delta) > 0.02*steps):
        raise ValueError("Plotted intersection differs from the optimizer by over 2% of a grid interval")
    intersection_tunes = generate(candidate(baseline, *intersection))["full_tunes"]
    np.testing.assert_allclose(intersection_tunes, TARGET, rtol=0, atol=1e-6)
    for suffix in ("pdf", "png"):
        fig.savefig(OUTPUT / f"dba_tune_matching.{suffix}", dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    np.savez_compressed(OUTPUT / "tune_scan.npz", drift_length_m=ld, g_m2=strength,
                        nu_x=tunes[..., 0], nu_y=tunes[..., 1], stable=stable,
                        stable_x=stable_planes[..., 0], stable_y=stable_planes[..., 1],
                        half_trace_x=half_trace[..., 0], half_trace_y=half_trace[..., 1])
    ld_grid, g_grid = np.meshgrid(ld, strength)
    np.savetxt(OUTPUT / "tune_scan.csv.gz", np.column_stack([
        ld_grid.ravel(), g_grid.ravel(), tunes[..., 0].ravel(), tunes[..., 1].ravel(),
        stable.ravel(), stable_planes[..., 0].ravel(), stable_planes[..., 1].ravel()]),
        delimiter=",", comments="", fmt=["%.12g", "%.12g", "%.16g", "%.16g", "%d", "%d", "%d"],
        header="drift_length_m,g_m2,nu_x,nu_y,stable,stable_x,stable_y")
    source_paths = [Path(__file__).resolve(), REFERENCE / "sources.json"] + [
        REFERENCE / name for name in ("inputs/machine.py", "inputs/optimize.py", "inputs/cell.json",
                                      "baseline/machine.json", "baseline/matched-cell.json", "baseline/matched-machine.json")]
    summary = {
        "model": "Existing independent quadratic canonical Hamiltonian; exact hard-edge element maps; zero current; no OPALX.",
        "tune_branch": "Six times the reference cell phase in (0,2*pi), with orientation selected by M12; no principal-phase folding.",
        "grid_shape_g_by_drift": [len(strength), len(ld)], "grid_steps_ld_g": steps.tolist(),
        "drift_bounds_m": LD_BOUNDS, "g_bounds_m2": G_BOUNDS,
        "sampled_points": int(stable.size), "unstable_points": int((~stable).sum()),
        "maximum_absolute_cell_half_trace_xy": np.max(np.abs(half_trace), axis=(0, 1)).tolist(),
        "stable_tune_ranges_xy": [[float(np.nanmin(tunes[..., i][stable])), float(np.nanmax(tunes[..., i][stable]))] for i in (0, 1)],
        "baseline": {"ld_g": parameters(baseline).tolist(), "full_tunes": machines["baseline"]["full_tunes"]},
        "matched": {"ld_g": parameters(matched).tolist(), "full_tunes": machines["matched"]["full_tunes"]},
        "plotted_contour_intersection_ld_g": intersection.tolist(),
        "intersection_minus_optimizer_ld_g": delta.tolist(),
        "reference_full_tunes_at_plotted_intersection": intersection_tunes,
        "grid_vs_reference_max_tune_difference_25_checks": discrepancy,
        "limits": "Finite parameter grid; stability refers to transverse linear cell optics, not collective, nonlinear or numerical-tracking stability.",
        "source_sha256": {str(path.relative_to(OUTPUT.parent)): digest(path) for path in source_paths},
        "versions": {"numpy": np.__version__, "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "output_sha256": {name: digest(OUTPUT / name) for name in
                          ("dba_tune_matching.pdf", "dba_tune_matching.png", "tune_scan.npz", "tune_scan.csv.gz")},
    }
    (OUTPUT / "verification.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({key: summary[key] for key in ("sampled_points", "unstable_points", "baseline", "matched",
                      "intersection_minus_optimizer_ld_g", "reference_full_tunes_at_plotted_intersection")}, indent=2))


if __name__ == "__main__":
    main()

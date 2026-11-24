#!/usr/bin/env python3
"""Plot transverse betatron resonance lines and an optional working point."""

import argparse
from math import ceil, floor, gcd, isfinite
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D


def resonance_segments(order, xlim, ylim):
    """Yield the visible segments whose lowest resonance order is `order`."""
    xmin, xmax = xlim
    ymin, ymax = ylim

    # Use positive m, plus positive n when m is zero, to remove sign duplicates.
    for m in range(order + 1):
        n_abs = order - m
        n_values = (n_abs, -n_abs) if m and n_abs else (n_abs,)
        for n in n_values:
            y_terms = (n * ymin, n * ymax)
            k_min = ceil(m * xmin + min(y_terms))
            k_max = floor(m * xmax + max(y_terms))
            for k in range(k_min, k_max + 1):
                # Reduce m, n and k together: 2 Qx = 1 must remain second order.
                if gcd(m, n, k) != 1:
                    continue
                if n == 0:
                    x = k / m
                    yield [(x, ymin), (x, ymax)]
                elif m == 0:
                    y = k / n
                    yield [(xmin, y), (xmax, y)]
                else:
                    x_at_y_edges = ((k - n * ymin) / m, (k - n * ymax) / m)
                    left = max(xmin, min(x_at_y_edges))
                    right = min(xmax, max(x_at_y_edges))
                    if left < right:
                        yield [(left, (k - m * left) / n), (right, (k - m * right) / n)]


def plot_tune_diagram(max_order, xlim, ylim, working_point=None):
    """Return a Matplotlib figure and axes for the given tune window."""
    fig, ax = plt.subplots(figsize=(7.5, 6), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.14, h_pad=0.12)
    ax.set(
        xlim=xlim,
        ylim=ylim,
        xlabel=r"Horizontal tune $Q_x$",
        ylabel=r"Vertical tune $Q_y$",
        title="Transverse tune diagram",
    )
    ax.set_aspect("equal", adjustable="box")
    # Let the integer resonances remain visible along the plot boundaries.
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=3, color="0.4")

    colors = plt.get_cmap("tab10").colors
    handles = []
    for order in range(1, max_order + 1):
        segments = list(resonance_segments(order, xlim, ylim))
        if segments:
            color = colors[(order - 1) % len(colors)]
            width = max(0.55, 1.8 - 0.24 * (order - 1))
            ax.add_collection(
                LineCollection(segments, colors=[color], linewidths=width, clip_on=False,
                               zorder=2 + 1 / order)
            )
            handles.append(Line2D([], [], color=color, lw=width, label=str(order)))

    if working_point is not None:
        qx, qy = working_point
        marker = ax.scatter(
            qx, qy, s=65, color="#17202a", edgecolor="white", linewidth=1.1,
            zorder=4, clip_on=False, label=f"({qx:g}, {qy:g})"
        )
        handles.append(marker)

    if handles:
        ax.legend(handles=handles, title="Order / working point",
                  loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False)
    return fig, ax


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-order", type=int, default=5, help="highest resonance order (default: 5)")
    parser.add_argument("--xlim", nargs=2, type=float, default=(0, 1), metavar=("MIN", "MAX"))
    parser.add_argument("--ylim", nargs=2, type=float, default=(0, 1), metavar=("MIN", "MAX"))
    parser.add_argument("--working-point", nargs=2, type=float, metavar=("QX", "QY"))
    parser.add_argument("--output", type=Path, help="save to a file such as tunes.png or tunes.pdf")
    args = parser.parse_args()

    if args.max_order < 1:
        parser.error("--max-order must be at least 1")
    for option, (low, high) in (("--xlim", args.xlim), ("--ylim", args.ylim)):
        if not (isfinite(low) and isfinite(high) and low < high):
            parser.error(f"{option} needs two finite values in increasing order")
    if args.working_point is not None:
        qx, qy = args.working_point
        if not (args.xlim[0] <= qx <= args.xlim[1] and args.ylim[0] <= qy <= args.ylim[1]):
            parser.error("--working-point must be inside the plot window")

    fig, _ = plot_tune_diagram(args.max_order, args.xlim, args.ylim, args.working_point)
    if args.output:
        fig.savefig(args.output, dpi=200)
    else:
        plt.show()


if __name__ == "__main__":
    main()

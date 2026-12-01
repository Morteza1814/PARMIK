"""Draw the compact Figure 4 using the measured eight-core alignment times and recall reports."""
import argparse
from itertools import product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from plot_figures_4b_5 import OTHER_TOOLS, POLISHED, REPO, load_counts, recall
from plot_kmer_cluster import save_cluster
from timeVSrecall_PARMIK_BLAST_fig10 import (
    COMPARISONS, PAIRS, PANEL_PI, QUERY_SETS, R, READ_LIMITS, TOOLS, Comparison, load_points,
)


TEAL, INK = "#28665F", "#222222"
# Fill, outline and numeral colors for the numbered circles and matching bars.
STYLES = {
    "parmik-m4": ("PARMIK M=4", TEAL, TEAL, "white"),
    "parmik-m7": ("PARMIK M=7", "white", TEAL, TEAL),
    "IKT5000_SC1": ("PARMIK IKT 5000", "#DBEAE7", TEAL, INK),
    "blast": ("BLAST", "#242424", "#242424", "white"),
    "bowtie2": ("Bowtie 2", "#929292", "#505050", "black"),
    "minimap2": ("minimap2", "#E5E5E5", "#858585", INK),
}
TIME_SERIES = ("parmik-m4", "parmik-m7", *OTHER_TOOLS)
RECALL_SERIES = (*POLISHED, *OTHER_TOOLS)
RESULTS_DIR = REPO / "figure-results/figure4"
PAGE_INCHES = (7, 4.5)
C_LEFT, C_BOTTOM, C_WIDTH = 3.94, .10, 3.0  # inches on the finished page
QUERY_NAMES = {"NC_045512": "Wuhan-Hu-1", "SarsGenome": "SARS-1"}
BADGE_DIAMETER = 8.6  # print points


def label_positions(anchors, bounds):
    """Center numbered circles on their measurements when space permits."""
    angles = np.arange(24) * 2 * np.pi / 24
    directions = np.column_stack((np.cos(angles), np.sin(angles)))
    offsets = np.vstack([np.zeros((1, 2)), *[r * directions for r in range(7, 62, 2)]])
    distance = np.linalg.norm(offsets, axis=1)
    nearest = np.linalg.norm(anchors[:, None] - anchors, axis=2)
    np.fill_diagonal(nearest, np.inf)
    positions = anchors.copy()
    used = []
    # Dense groups get first choice. Distance is the tiebreaker among clear positions.
    for i in np.argsort(nearest.min(axis=1), kind="stable"):
        candidates = anchors[i] + offsets
        within = ((candidates >= bounds[0]) & (candidates <= bounds[1])).all(axis=1)
        choices = candidates[within]
        cost = distance[within].copy()
        others = np.delete(anchors, i, axis=0)
        near_anchor = np.linalg.norm(choices[:, None] - others, axis=2).min(axis=1)
        cost += 12 * np.maximum(0, BADGE_DIAMETER / 2 + .75 - near_anchor)
        # Prefer leaders that leave a cluster without crossing another measurement.
        neighbors = anchors[nearest[i] < 20] - anchors[i]
        if len(neighbors):
            direction = offsets[within] / np.maximum(distance[within, None], 1)
            along = direction @ neighbors.T
            across = np.abs(direction[:, 0, None] * neighbors[:, 1] - direction[:, 1, None] * neighbors[:, 0])
            on_leader = (along > 1) & (along < distance[within, None])
            cost += 5 * (on_leader * np.maximum(0, 2.8 - across)).sum(axis=1)
        if used:
            near_number = np.linalg.norm(choices[:, None] - used, axis=2).min(axis=1)
            cost += 100 * np.maximum(0, BADGE_DIAMETER + 1 - near_number)
        positions[i] = choices[np.argmin(cost)]
        used.append(positions[i])
    return positions


def time_panel(ax, points, pi):
    panel = [(task, r, t) for task, r, t in points if task.pi == pi]
    coords = [(r, t) for _, r, t in panel]
    # The axes and their log transforms are fixed before computing label offsets.
    points_per_pixel = 72 / ax.figure.dpi
    anchors = ax.transData.transform(coords) * points_per_pixel
    bounds = ax.bbox.get_points() * points_per_pixel + [[5.8, 5.8], [-5.8, -5.8]]
    positions = label_positions(anchors, bounds)
    for (task, r, t), anchor, pos in zip(panel, anchors, positions):
        _, face, edge, digit = STYLES[task.tool]
        x, y = ax.transData.inverted().transform(pos / points_per_pixel)
        if np.linalg.norm(pos - anchor) > BADGE_DIAMETER / 2:
            ax.plot([r, x], [t, y], color=edge, linewidth=.6, zorder=2)
            ax.plot(r, t, marker=".", color=edge, markersize=3, zorder=3)
        ax.plot(x, y, marker="o", markersize=BADGE_DIAMETER, markerfacecolor=face,
                markeredgecolor=edge, markeredgewidth=.75, zorder=4)
        ax.text(x, y, str(PAIRS[task.query, task.dataset]), ha="center", va="center",
                fontsize=6.5, weight="bold", color=digit, zorder=5)


def experiment_key(fig):
    x, y = .802, .901
    fig.text(x, y, "Experiment key", fontsize=8.3, weight="bold", va="center")
    for query in QUERY_SETS:
        y -= .044
        fig.text(x, y, f"{QUERY_NAMES[query]} queries", fontsize=7.6, weight="bold", va="center")
        for dataset in READ_LIMITS:
            y -= .029
            fig.text(x, y, str(PAIRS[query, dataset]), fontsize=7.2, weight="bold", va="center")
            fig.text(x + .021, y, dataset, fontsize=7.2, va="center")


def recall_panel(ax, root):
    pairs = list(product(READ_LIMITS, QUERY_SETS))
    groups = np.arange(len(pairs), dtype=float) + .35 * (np.arange(len(pairs)) // 2)
    for i, (dataset, query) in enumerate(pairs):
        counts = load_counts(root, dataset, query, RECALL_SERIES)
        for key, offset in zip(RECALL_SERIES, np.linspace(-.34, .34, len(RECALL_SERIES))):
            x, y = groups[i] + offset, recall(counts[key][R])
            _, face, edge, _ = STYLES[key]
            ax.bar(x, y, width=.165, facecolor=face, edgecolor=edge, linewidth=.45,
                   hatch="//" if key == "IKT5000_SC1" else None)
    ax.set(xlim=(groups[0] - .55, groups[-1] + .55), ylim=(0, 105),
           ylabel="Recall Rate (%)", yticks=[0, 25, 50, 75, 100],
           xticks=groups, xticklabels=[str(PAIRS[q, d]) for d, q in pairs])
    ax.tick_params(axis="x", length=0)
    for i, dataset in enumerate(READ_LIMITS):
        left, right = groups[2 * i:2 * i + 2]
        ax.plot([left - .38, right + .38], [-.15, -.15], transform=ax.get_xaxis_transform(),
                color="#888888", linewidth=.5, clip_on=False)
        ax.text((left + right) / 2, -.18, dataset, transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=6.8)
    handles = []
    for key in RECALL_SERIES:
        label, face, edge, _ = STYLES[key]
        handles.append(Patch(label="PARMIK IKT all" if key == "parmik-m4" else label,
                             facecolor=face, edgecolor=edge, linewidth=.5,
                             hatch="//" if key == "IKT5000_SC1" else None))
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.02), ncols=3,
              fontsize=7.1, columnspacing=1.1, handlelength=1.2, handletextpad=.4,
              labelspacing=.32, frameon=False, borderaxespad=0)


def charts(comparison_root, tools_root):
    tasks = [Comparison(d, q, pi, key, 8) for q, d, pi, key in
             product(QUERY_SETS, READ_LIMITS, PANEL_PI, TIME_SERIES)]
    points, _ = load_points(tasks, comparison_root, tools_root, allow_partial=False)
    times = [minutes for _, _, minutes in points]
    fig = plt.figure(figsize=PAGE_INCHES)
    top = fig.add_gridspec(1, 3, left=.079, right=.783, bottom=.515, top=.899, wspace=.10)
    axes = [fig.add_subplot(slot) for slot in top]
    bars = fig.add_axes([.079, .092, .463, .241])
    for ax in [*axes, bars]:
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_linewidth(.6)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E2E2E2", linewidth=.45)
        ax.tick_params(length=2.5, width=.6, pad=2)
    for i, (ax, pi) in enumerate(zip(axes, PANEL_PI)):
        ax.set(xlim=(0, 111), xticks=[0, 25, 50, 75, 100], yscale="log",
               ylim=(min(times) / 1.6, max(times) * 1.65))
        ax.set_title(f"PI = {pi}%", fontsize=8.5, pad=3)
        ax.minorticks_off()
        if i == 0:
            ax.set_ylabel("Time (Minutes)")
        else:
            ax.tick_params(left=False, labelleft=False)
    axes[1].set_xlabel("Recall Rate (%)", labelpad=1.5)
    for ax, pi in zip(axes, PANEL_PI):
        time_panel(ax, points, pi)
    recall_panel(bars, comparison_root)
    experiment_key(fig)
    for letter, x, y in [("A", .012, .926), ("B", .012, .39), ("C", C_LEFT / PAGE_INCHES[0], .39)]:
        fig.text(x, y, letter, weight="bold", fontsize=10.5)
    handles = [Line2D([], [], label=STYLES[k][0], marker="o", linestyle="none", markersize=6,
                      markerfacecolor=STYLES[k][1], markeredgecolor=STYLES[k][2]) for k in TIME_SERIES]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.434, .996), ncols=5,
               fontsize=7.5, columnspacing=1.2, handletextpad=.35, handlelength=.9,
               frameon=False, borderaxespad=0)
    return fig


def save_figure(fig, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        work = Path(tmp).resolve()
        fig.savefig(work / "charts.pdf")
        save_cluster(work / "cluster.pdf")
        width, height = (v * 72 for v in PAGE_INCHES)
        # Keep the same proportions as the standalone alignment panel.
        (work / "assembled.tex").write_text(
            "\\documentclass[border=0pt]{standalone}\n\\pdfminorversion=7\n\\usepackage{graphicx}\n"
            "\\begin{document}\n\\setlength{\\unitlength}{1bp}%\n"
            f"\\begin{{picture}}({width},{height})%\n"
            "\\put(0,0){\\includegraphics{charts.pdf}}%\n"
            f"\\put({C_LEFT*72},{C_BOTTOM*72}){{\\includegraphics[width={C_WIDTH*72}bp]{{cluster.pdf}}}}%\n"
            "\\end{picture}\n\\end{document}\n"
        )
        build = subprocess.run(["pdflatex", "-halt-on-error", "-interaction=nonstopmode", "assembled.tex"],
                               cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if build.returncode:
            raise RuntimeError(build.stdout[-2000:])
        (work / "assembled.pdf").replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison-root", type=Path, default=COMPARISONS)
    parser.add_argument("--tools-root", type=Path, default=TOOLS)
    parser.add_argument("--output", type=Path, default=RESULTS_DIR / "alignment_time_and_recall.pdf")
    args = parser.parse_args()
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8.5,
                         "legend.fontsize": 8, "pdf.fonttype": 42, "text.color": INK,
                         "hatch.linewidth": .45})
    fig = charts(args.comparison_root, args.tools_root)
    save_figure(fig, args.output)
    plt.close(fig)
    print(args.output)


if __name__ == "__main__":
    main()

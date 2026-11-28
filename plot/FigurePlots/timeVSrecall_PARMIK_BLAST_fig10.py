"""Figure 4(a): alignment time versus baseline-pair recall at R=30."""
import argparse
import math
import sys
from itertools import product
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from baseline_counts import read_baseline_counts

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "experiments/figure4a"))
from figure4a_config import ALIGN_CORES, QUERY_SETS, READ_LIMITS, TOOLS, add_selection, positive_int, selection
from run_comparisons import COMPARISONS, PANEL_PI, Comparison

R = 30
STYLES = {
    "parmik-m7": ("PARMIK [M=7]", "dodgerblue"), "parmik-m4": ("PARMIK [M=4]", "navy"),
    "blast": ("BLAST", "firebrick"), "bowtie2": ("Bowtie", "darkgreen"),
    "minimap2": ("minimap2", "rebeccapurple"),
}
PAIRS = {pair: i for i, pair in enumerate(product(QUERY_SETS, READ_LIMITS), 1)}


def load_points(tasks, comparison_root, tools_root, allow_partial):
    points, missing, denominators = [], [], {}
    for task in tasks:
        report = task.report(comparison_root)
        run_dir = task.spec.result_dir(tools_root)
        # Use the measured repeat (Slurm 7007906) at all PIs for this one alignment.
        if (task.dataset, task.query, task.tool, task.align_cores) == ("SRR12432009", "NC_045512", "bowtie2", 8):
            run_dir = run_dir.with_name(run_dir.name + "-repeat1")
        timing = run_dir / ("time_" + task.label)
        absent = [p for p in (report, run_dir / "completed-job", timing) if not p.is_file()]
        if absent:
            missing.append(f"{task.key}: {', '.join(map(str, absent))}")
            continue
        counts = read_baseline_counts(report)
        if R not in counts:
            raise ValueError(f"{report}: no row for R={R}")
        tp, fn = counts[R]
        group = task.dataset, task.query, task.pi
        if denominators.setdefault(group, tp + fn) != tp + fn:
            raise ValueError(f"{report}: eligible baseline count differs between tools for {group} at R={R}")
        minutes = float(timing.read_text().strip())
        if not math.isfinite(minutes) or minutes <= 0:
            raise ValueError(f"{timing}: expected positive elapsed minutes")
        recall = 100 * tp / (tp + fn) if tp + fn else 0.0
        points.append((task, recall, minutes))
    if missing and not allow_partial:
        raise ValueError(f"{len(missing)} points missing inputs. First: {missing[0]}")
    if not points:
        raise ValueError("No selected points have both corrected recall and alignment time")
    return points, missing


def label_pairs(ax, points):
    # Work in points so the numbered circles keep the same spacing on a log axis.
    scale = ax.figure.dpi / 72
    centers = [tuple(ax.transData.transform((x, y)) / scale) for _, x, y in points]
    bounds = ax.bbox.padded(-8 * scale)
    # The panel has no right spine. Use part of the gutter for labels clustered at 100%.
    bounds.x1 += 20 * scale
    offsets = [(0, 0)] + [(r * math.cos(a), r * math.sin(a))
                            for r in range(4, 65, 4)
                            for a in map(math.radians, range(0, 360, 30))]
    used = []
    for i, ((task, x, y), (cx, cy)) in enumerate(zip(points, centers)):
        others = centers[:i] + centers[i + 1:]
        best = None
        for dx, dy in offsets:
            pos = (cx + dx, cy + dy)
            if not bounds.contains(pos[0] * scale, pos[1] * scale):
                continue
            # Keep labels apart and avoid covering other measured coordinates.
            clearance = min([0] + [math.dist(pos, p) - 16 for p in used] +
                            [math.dist(pos, p) - 8 for p in others])
            if best is None or clearance > best[0]:
                best = clearance, dx, dy, pos
            if clearance == 0:
                break
        _, dx, dy, pos = best
        used.append(pos)
        color = STYLES[task.tool][1]
        if dx or dy:
            ax.plot(x, y, ".", color=color, markersize=4, zorder=2)
            ax.annotate("", (x, y), xytext=(dx, dy), textcoords="offset points", zorder=1,
                        arrowprops=dict(arrowstyle="-", color=color, lw=.8, shrinkA=0, shrinkB=0))
        ax.annotate(str(PAIRS[task.query, task.dataset]), (x, y), xytext=(dx, dy),
                    textcoords="offset points", ha="center", va="center", fontsize=10,
                    color="white", bbox=dict(boxstyle="circle,pad=.12", fc=color, ec="none"), zorder=3)


def draw(points, pis, output, selected_pairs, total):
    fig = plt.figure(figsize=(3.6 * len(pis) + 3.15, 4.25))
    layout = fig.add_gridspec(1, len(pis) + 1, width_ratios=[1] * len(pis) + [1.04],
                              left=.7 / fig.get_figwidth(), right=.99, bottom=.16, top=.9, wspace=.32)
    axes = {pi: fig.add_subplot(layout[i]) for i, pi in enumerate(pis)}
    key = fig.add_subplot(layout[-1])
    key.set_axis_off()
    times = [minutes for _, _, minutes in points]
    for pi, ax in axes.items():
        ax.set(xlim=(0, 106), yscale="log", xticks=[0, 25, 50, 75, 100],
               ylim=(min(times) / 1.35, max(times) * 1.35))
        ax.set_title(f"PI = {pi}%", fontsize=15)
        ax.set_xlabel("Recall Rate (%)", fontsize=13)
        ax.set_ylabel("Time (Minutes)", fontsize=13)
        ax.tick_params(labelsize=11)
        ax.spines[["top", "right"]].set_visible(False)
    names = {"NC_045512": "Wuhan-Hu-1", "SarsGenome": "Sars-1"}
    pairs = [pair for pair in PAIRS if pair in selected_pairs]
    for j, (q, d) in enumerate(pairs):
        y = .97 - j * .073
        key.text(.025, y, str(PAIRS[q, d]), ha="center", va="center", color="white", fontsize=10,
                 bbox=dict(boxstyle="circle,pad=.12", fc="black", ec="none"))
        key.text(.10, y, f"{names[q]} vs. {d}", va="center", fontsize=11)
    used = {t.tool for t, _, _ in points}
    handles = [Line2D([], [], marker="o", ls="", color=c, markersize=10, label=n)
               for t, (n, c) in STYLES.items() if t in used]
    key.legend(handles=handles, loc="upper left", bbox_to_anchor=(-.048, .94 - len(pairs) * .073),
               borderaxespad=0, frameon=False, fontsize=11, labelspacing=.25, handlelength=1)
    if len(points) < total:
        fig.text(.99, .01, f"Partial figure · {len(points)} of {total} points", ha="right", fontsize=9)
    fig.canvas.draw()
    for pi, ax in axes.items():
        label_pairs(ax, [point for point in points if point[0].pi == pi])
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison_root", type=Path, nargs="?", default=COMPARISONS)
    parser.add_argument("--tools-root", type=Path, default=TOOLS, help="root of the alignment result directories")
    parser.add_argument("--alignment-cores", type=positive_int, default=ALIGN_CORES)
    add_selection(parser, "datasets", READ_LIMITS, ["all"])
    add_selection(parser, "queries", QUERY_SETS, ["all"])
    add_selection(parser, "tools", STYLES, ["all"])
    parser.add_argument("--pi", nargs="+", type=int, choices=PANEL_PI, default=list(PANEL_PI))
    parser.add_argument("--include-minimap2", action="store_true", help="include minimap2 (already in default selection)")
    parser.add_argument("--allow-partial", action="store_true", help="label a preview with the available point count")
    dest = parser.add_mutually_exclusive_group()
    dest.add_argument("--output-dir", type=Path, default=REPO / "figure-results/figure4")
    dest.add_argument("--output", type=Path, help="choose the complete output filename")
    args = parser.parse_args()
    try:
        datasets = selection(args.datasets, READ_LIMITS)
        queries = selection(args.queries, QUERY_SETS)
        tools = selection(args.tools, STYLES)
        if args.include_minimap2 and "minimap2" not in tools:
            tools.append("minimap2")
        pis = list(dict.fromkeys(args.pi))
        tasks = [Comparison(d, q, pi, tool, args.alignment_cores) for q, d, pi, tool in product(queries, datasets, pis, tools)]
        points, missing = load_points(tasks, args.comparison_root, args.tools_root, args.allow_partial)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    suffix = "_partial" if missing else ""
    output = args.output or args.output_dir / f"figure_4a_{args.alignment_cores}core{suffix}.pdf"
    draw(points, pis, output, set(product(queries, datasets)), len(tasks))
    print(f"Saved {len(points)}/{len(tasks)} points to {output}")


if __name__ == "__main__":
    main()

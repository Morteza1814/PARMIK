"""Draw Figure 3 from the corrected eight-core comparison reports at PI 90%."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerTuple
import numpy as np

from plot_alignment_time_and_recall import STYLES as BAR_STYLES
from plot_figures_4b_5 import COMPARISONS, OTHER_TOOLS, REPO, load_counts
from plot_recall_and_polishing import series_line
from recall_PARMIK_BLAST_fig3 import calculate_recall_rate


def draw(root):
    tools = ("parmik-m4", *OTHER_TOOLS)
    counts = load_counts(root, "SRR12432009", "NC_045512", tools)
    thresholds = np.arange(11, 151)
    detail = (thresholds >= 21) & (thresholds <= 34)
    fig, (curves, bars) = plt.subplots(1, 2, sharey=True, figsize=(7, 2.35))
    fig.subplots_adjust(left=.087, right=.99, bottom=.205, top=.805, wspace=.12)

    handles, labels = [], []
    width = .20
    for i, key in enumerate(tools):
        tp, fn = np.array([counts[key][r] for r in thresholds], dtype=object).T
        rates = calculate_recall_rate(tp, fn)
        series_line(curves, key, thresholds, rates)
        name, fill, edge, _ = BAR_STYLES[key]
        offset = (i - (len(tools) - 1) / 2) * width
        group = bars.bar(thresholds[detail] + offset, rates[detail], width=width,
                         facecolor=fill, edgecolor=edge, linewidth=.45)
        handles.append((curves.lines[-1], group[0]))
        labels.append("PARMIK" if key == "parmik-m4" else name)

    curves.set(xlim=(9.5, 151.5), xticks=[11, 30, 60, 90, 120, 150],
               ylim=(0, 103), yticks=[0, 25, 50, 75, 100], ylabel="Baseline Recall (%)")
    bars.set(xlim=(20.4, 34.6), xticks=thresholds[detail])
    for ax, letter in zip((curves, bars), "AB"):
        ax.set_xlabel("Minimum Alignment Size (R)")
        ax.annotate(letter, (0, 1), xycoords="axes fraction", xytext=(0, 5),
                    textcoords="offset points", fontsize=10.5, weight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_linewidth(.6)
        ax.tick_params(length=2.5, width=.6, pad=2)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E2E2E2", linewidth=.45)

    fig.legend(handles, labels, handler_map={tuple: HandlerTuple(ndivide=None, pad=.28)},
               ncols=4, loc="upper center", bbox_to_anchor=(.5, .995), frameon=False,
               handlelength=3.4, handletextpad=.5, columnspacing=1.6, borderaxespad=0)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison-root", type=Path, default=COMPARISONS)
    parser.add_argument("--output", type=Path,
                        default=REPO / "figure-results/figure3/baseline_recall_by_length.pdf")
    args = parser.parse_args()
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.25, "axes.labelsize": 8.5,
                         "legend.fontsize": 8, "pdf.fonttype": 42, "text.color": "#222222"})
    fig = draw(args.comparison_root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output)
    plt.close(fig)
    print(args.output)


if __name__ == "__main__":
    main()

"""Draw the compact Figure 5 from the same comparison reports as the original."""
import argparse
import math
from pathlib import Path

from plot_figures_4b_5 import (
    COMPARISONS, OTHER_TOOLS, POLISHED, REPO, UNPOLISHED,
    comparison_path, length_differences, load_counts, recall,
)
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, MultipleLocator


TEAL = "#28665F"
STYLES = {
    "parmik-m4": ("PARMIK, IKT all, polished", TEAL, "-", ""),
    "IKT0_SC0": ("PARMIK, IKT all, unpolished", TEAL, "none", "o"),
    "IKT5000_SC1": ("PARMIK, IKT 5000, polished", "#477C74", "--", ""),
    "IKT5000_SC0": ("PARMIK, IKT 5000, unpolished", "#477C74", "none", "D"),
    "blast": ("BLAST", "#242424", "-", "^"),
    "bowtie2": ("Bowtie 2", "#505050", "--", "s"),
    "minimap2": ("minimap2", "#626262", "-.", "v"),
    "baseline": ("Baseline (C)", "#303030", ":", ""),
}


def line_style(key):
    label, color, style, marker = STYLES[key]
    return dict(label=label, color=color, linestyle=style, marker=marker,
                linewidth=1.15, markersize=4, markerfacecolor="white", markeredgewidth=.85)


def series_line(ax, key, thresholds, values):
    # Stagger the symbols along the measured thresholds where competitor lines meet.
    spacing = None
    if key in OTHER_TOOLS:
        step = 15 if len(thresholds) > 10 else 3
        spacing = (OTHER_TOOLS.index(key) * (step // 3), step)
    ax.plot(thresholds, values, markevery=spacing, **line_style(key))


def draw(root):
    dataset, query = "SRR12432009", "NC_045512"
    counts = load_counts(root, dataset, query, POLISHED + UNPOLISHED + OTHER_TOOLS)
    control = counts["parmik-m4"]
    path = comparison_path(root, dataset, query, "parmik-m4").with_name("cmp_Baseline_parmik_CmpAlnSz_tp.txt")
    bins = length_differences(path, control[1][0])

    fig, ((wide, detail), (pairs, hist)) = plt.subplots(2, 2, figsize=(7, 3.95))
    fig.subplots_adjust(left=.096, right=.987, bottom=.105, top=.842, wspace=.35, hspace=.69)
    for ax, letter in zip((wide, detail, pairs, hist), "ABCD"):
        ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(0, 5),
                    textcoords="offset points", fontsize=10.5, weight="bold", va="baseline")
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_linewidth(.6)
        ax.tick_params(length=2.5, width=.6, pad=2)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E3E3E3", linewidth=.45)

    full_r, zoom_r = range(11, 151), range(26, 36)
    for key in POLISHED + OTHER_TOOLS:
        series_line(wide, key, full_r, [recall(counts[key][r]) for r in full_r])
    series_line(pairs, "baseline", zoom_r, [sum(control[r]) for r in zoom_r])
    for key in OTHER_TOOLS + POLISHED + UNPOLISHED:
        series_line(detail, key, zoom_r, [recall(counts[key][r]) for r in zoom_r])
        series_line(pairs, key, zoom_r, [counts[key][r][0] for r in zoom_r])

    wide.set(xlim=(9, 152), xticks=[11, 30, 60, 90, 120, 150], ylim=(0, 103), yticks=[0, 25, 50, 75, 100])
    detail.set(ylim=(80, 101), yticks=[80, 85, 90, 95, 100])
    for ax in (wide, detail):
        ax.set_ylabel("Recall Rate (%)")
    for ax in (detail, pairs):
        ax.set(xlim=(25.7, 35.3), xticks=zoom_r)
    for ax in (wide, detail, pairs):
        ax.set_xlabel("Minimum Alignment Size (R)")
    pairs.set_ylabel("No. of TP (×10^7)")
    pairs.yaxis.set_major_locator(MultipleLocator(1_000_000))
    pairs.yaxis.set_major_formatter(FuncFormatter(lambda n, _: f"{n / 1e7:.1f}"))

    delta, frequency = zip(*sorted((delta, n) for delta, n in bins.items() if n))
    colors = [TEAL if d > 0 else "#222222" if d == 0 else "#878787" for d in delta]
    hist.bar(delta, frequency, width=1, color=colors, linewidth=0)
    hist.set(yscale="log", xlabel="Number of Base Pairs", ylabel="Number of Alignments",
             xticks=[-20, 0, 30, 60, 90, 120], ylim=(.65, 10 ** math.ceil(math.log10(max(frequency) * 1.1))))
    hist.yaxis.set_major_locator(LogLocator(base=10, subs=(1,), numticks=7))
    hist.minorticks_off()

    handles = [Line2D([], [], **line_style(key)) for key in STYLES]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.51, .997), ncols=4,
               frameon=False, handlelength=1.9, handletextpad=.45, columnspacing=1.2,
               borderaxespad=0, labelspacing=.4)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison-root", type=Path, default=COMPARISONS)
    parser.add_argument("--output", type=Path, default=REPO / "figure-results/figure5/recall_and_polishing.pdf")
    args = parser.parse_args()
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.25, "legend.fontsize": 8,
                         "axes.labelsize": 8.5, "pdf.fonttype": 42, "text.color": "#222222"})
    fig = draw(args.comparison_root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, metadata={"Title": "Recall and polishing"})
    plt.close(fig)
    print(args.output)


if __name__ == "__main__":
    main()

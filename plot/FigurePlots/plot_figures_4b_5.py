"""Draw manuscript Figures 4(b) and 5 from the corrected PI 90% comparison reports."""
import argparse
import sys
from itertools import product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, LogLocator
import numpy as np

from baseline_counts import read_baseline_counts

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "experiments/figure4a"))
from run_comparisons import COMPARISONS, QUERY_SETS, READ_LIMITS, Comparison

# The variant suffix selects the actual one-core historical alignment. Other
# series use the eight-core reports also used in Figures 3 and 4(a).
POLISHED = ("parmik-m4", "IKT5000_SC1")
UNPOLISHED = ("IKT0_SC0", "IKT5000_SC0")
OTHER_TOOLS = ("blast", "bowtie2", "minimap2")
LABELS = {
    "parmik-m4": "PARMIK [IKT=all, Polishing]",
    "IKT5000_SC1": "PARMIK [IKT=5000, Polishing]",
    "IKT0_SC0": "PARMIK [IKT=all]",
    "IKT5000_SC0": "PARMIK [IKT=5000]",
    "blast": "BLAST", "bowtie2": "Bowtie", "minimap2": "minimap2",
    "baseline": "Baseline",
}
FIG5_COLORS = {
    "parmik-m4": "navy", "IKT5000_SC1": "green",
    "IKT0_SC0": "skyblue", "IKT5000_SC0": "darkseagreen",
    "blast": "firebrick", "bowtie2": "darkorange", "minimap2": "rebeccapurple",
    "baseline": "grey",
}
FIG4_COLORS = {**FIG5_COLORS, "IKT5000_SC1": "dodgerblue", "bowtie2": "darkgreen"}
QUERY_LABELS = {"NC_045512": "Wuhan-Hu-1", "SarsGenome": "SarsGenome"}


def comparison_path(root, dataset, query, series):
    if series.startswith("IKT"):
        return Comparison(dataset, query, 90, "parmik-m4", 1, series).report(root)
    return Comparison(dataset, query, 90, series, 8).report(root)


def load_counts(root, dataset, query, series):
    counts = {}
    reference = None
    for key in series:
        path = comparison_path(root, dataset, query, key)
        counts[key] = read_baseline_counts(path)
        if counts[key].keys() != set(range(1, 256)):
            raise ValueError(f"Incomplete threshold report: {path}")
        totals = [sum(pair) for pair in counts[key].values()]
        if reference is not None and totals != reference:
            raise ValueError(f"Eligible baseline counts differ for {dataset}/{query}: {path}")
        reference = totals
    return counts


def recall(pair):
    tp, fn = pair
    if tp + fn == 0:
        raise ValueError("Recall is undefined at a plotted threshold with no eligible baseline pairs")
    return 100 * tp / (tp + fn)


def figure_4b(root):
    series = POLISHED + OTHER_TOOLS
    pairs = list(product(READ_LIMITS, QUERY_SETS))
    values = {key: [] for key in series}
    for dataset, query in pairs:
        counts = load_counts(root, dataset, query, series)
        for key in series:
            values[key].append(recall(counts[key][30]))

    fig, ax = plt.subplots(figsize=(10, 5))
    x = np.arange(len(pairs))
    width = .5 / len(series)
    for i, key in enumerate(series):
        offset = (i - (len(series) - 1) / 2) * width
        ax.bar(x + offset, values[key], width=width, color=FIG4_COLORS[key], label=LABELS[key])
    ax.set(xlim=(-.5, len(pairs) - .5), ylim=(0, 100), yticks=range(0, 101, 20))
    ax.set_ylabel("Recall Rate (%)", fontsize=16)
    ax.set_xticks(x, [f"{QUERY_LABELS[q]}\n{dataset}" for dataset, q in pairs], rotation=45)
    ax.tick_params(labelsize=14)
    ax.legend(loc="upper right", fontsize=14)
    fig.tight_layout()
    return fig


def length_differences(path, shared_pairs):
    # For each nonzero magnitude the comparator writes baseline-longer and tool-longer counts.
    bins = {}
    for i, line in enumerate(path.read_text().splitlines(), 1):
        delta, shorter, longer = map(int, line.split())
        if delta != i or min(shorter, longer) < 0:
            raise ValueError(f"Invalid length-difference bin: {path}:{i}")
        bins[-delta], bins[delta] = shorter, longer
    if len(bins) != 2 * 149:
        raise ValueError(f"Expected length differences 1..149 for the 150-bp experiment: {path}")
    # Equal lengths include ties resolved by edit distance. At R=1 the TP count
    # includes every shared pair, so subtracting the unequal bins retains these ties.
    bins[0] = shared_pairs - sum(bins.values())
    if bins[0] < 0:
        raise ValueError(f"Length-difference counts exceed the number of shared pairs: {path}")
    return bins


def figure_5(root):
    dataset, query = "SRR12432009", "NC_045512"
    series = (POLISHED[0], UNPOLISHED[0], POLISHED[1], UNPOLISHED[1]) + OTHER_TOOLS
    counts = load_counts(root, dataset, query, series)
    control = counts["parmik-m4"]
    directory = comparison_path(root, dataset, query, "parmik-m4").parent
    bins = length_differences(directory / "cmp_Baseline_parmik_CmpAlnSz_tp.txt", control[1][0])

    fig, axes = plt.subplots(4, 1, figsize=(8.5, 11))
    for panel, letter in zip(axes, "ABCD"):
        panel.text(-.1, 1.1, f"({letter})", transform=panel.transAxes, ha="right", va="top",
                   color="blue", fontsize=11.5, fontweight="bold")
        panel.tick_params(labelsize=9)

    wide = range(11, 151)
    zoom = np.arange(26, 36)
    ax, detail, tp_ax, hist = axes
    for key in POLISHED + OTHER_TOOLS:
        color = "darkseagreen" if key == "IKT5000_SC1" else FIG5_COLORS[key]
        ax.plot(wide, [recall(counts[key][r]) for r in wide], color=color, lw=.8, label=LABELS[key])
    ax.set(xticks=range(20, 151, 20), yticks=range(0, 101, 20))

    zoom_recall = {key: [recall(counts[key][r]) for r in zoom] for key in series}
    tp_counts = {"baseline": [sum(control[r]) for r in zoom]}
    tp_counts.update({key: [counts[key][r][0] for r in zoom] for key in series})
    for panel, values in ((detail, zoom_recall), (tp_ax, tp_counts)):
        width = .84 / len(values)
        for i, (key, heights) in enumerate(values.items()):
            panel.bar(zoom + i * width, heights, width=width, color=FIG5_COLORS[key], label=LABELS[key])
        panel.set_xticks(range(26, 37, 2))
    detail.set(ylim=(80, 100), yticks=range(80, 101, 5))
    for panel in (ax, detail):
        panel.set_ylabel("Recall Rate (%)", fontsize=10.5)
    tp_ax.set(ylim=(0, 14_000_000), yticks=range(0, 14_000_001, 2_000_000))
    tp_ax.yaxis.set_major_formatter(FuncFormatter(lambda n, _: f"{n / 1e7:.1f}" if n else "0"))
    tp_ax.set_ylabel("No. of TP (×10^7)", fontsize=10.5)
    for panel in (ax, detail, tp_ax):
        panel.set_xlabel("Minimum Alignment Size (R)", fontsize=10.5)
        panel.legend(loc="lower right", fontsize=8.8, labelspacing=.3)

    x, y = zip(*sorted((delta, count) for delta, count in bins.items() if count))
    hist.bar(x, y, color=["firebrick" if d < 0 else "navy" if d > 0 else "grey" for d in x])
    hist.set(yscale="log", xticks=range(-20, 133, 20))
    hist.yaxis.set_major_locator(LogLocator(base=10, numticks=15))
    hist.set_xlabel("Number of Base Pairs", fontsize=10.5)
    hist.set_ylabel("Number of Alignments", fontsize=10.5)
    hist.legend(handles=[Patch(color=color, label=f"{LABELS['parmik-m4']} {sign} Baseline")
                         for sign, color in zip(("<", "=", ">"), ("firebrick", "grey", "navy"))],
                loc="upper right", fontsize=8.8, labelspacing=.3)
    fig.tight_layout(pad=1, h_pad=.7)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure", choices=["4b", "5"])
    parser.add_argument("--comparison-root", type=Path, default=COMPARISONS)
    parser.add_argument("--output", type=Path, help="output PDF or image path")
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42})
    if args.figure == "4b":
        fig = figure_4b(args.comparison_root)
        default = REPO / "figure-results/figure4/figure_4b.pdf"
    else:
        fig = figure_5(args.comparison_root)
        default = REPO / "figure-results/figure5/figure_5.pdf"
    output = args.output or default
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)
    plt.close(fig)
    print(f"Saved {output}")


if __name__ == "__main__":
    main()

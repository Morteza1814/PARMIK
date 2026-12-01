"""Plot the best alignment per query from the saved comparison counts."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import Rectangle
import numpy as np

from plot_figure_6 import RESULTS_DIR, read_counts

TOOLS = ("BLAST", "BWA", "Bowtie", "minimap2")
NAMES = ("BLAST", "BWA", "Bowtie 2", "minimap2")
QUERY_COUNT = 29_754
RESULTS = ("PARMIK wins", "tied", "other wins", "other missing", "PARMIK missing")
HEADERS = ("PARMIK wins", "Tie", "Other wins", "PARMIK only", "Other only")
TEAL, CHARCOAL, LIGHT_GRAY = "#28665F", "#505050", "#E5E5E5"
INK, GRID = "#222222", "#DDDDDD"
# Matches the order of RESULTS. Patterns stay distinct from the solid PARMIK win in print.
OUTCOME_STYLES = ((TEAL, ""), (LIGHT_GRAY, ""), ("#BDBDBD", "...."),
                  ("#FFFFFF", "////"), ("#FFFFFF", "xxxx"))


def summarize(counts):
    outcomes = Counter()
    read_counts_by_tool = Counter()
    lengths = np.zeros((len(TOOLS), 11), dtype=int)
    parmik_only = defaultdict(Counter)
    for (tool, result, read, bp), n in counts.items():
        if tool not in TOOLS or result not in RESULTS:
            raise ValueError(f"Unexpected Figure 6 category: {tool}, {result}")
        missed = result in ("other missing", "PARMIK missing")
        if read not in (("-",) if missed else ("same", "different")) or (result == "tied" and bp):
            raise ValueError(f"Inconsistent Figure 6 outcome: {tool}, {result}, {read}, {bp}")
        outcomes[tool, result] += n
        if missed:
            if result == "other missing":
                parmik_only[tool][bp] += n
            continue
        read_counts_by_tool[tool, read] += n
        # Negative columns favor the other tool. Both kinds of edit-only wins belong at zero.
        distance = 1 + bisect_left((1, 2, 5, 10), bp) if bp else 0
        column = 5 - distance if result == "other wins" else 5 + distance
        lengths[TOOLS.index(tool), column] += n
    for i, tool in enumerate(TOOLS):
        total = sum(outcomes[tool, result] for result in RESULTS)
        if total != QUERY_COUNT:
            raise ValueError(f"Expected 29,754 queries for {tool}, found {total}")
        if lengths[i].sum() != total - outcomes[tool, "other missing"] - outcomes[tool, "PARMIK missing"]:
            raise ValueError(f"Inconsistent both-hit total for {tool}")
    return outcomes, read_counts_by_tool, lengths, parmik_only


def heading(fig, x, y, letter, title):
    fig.text(x, y, letter, fontsize=10, weight="bold")
    fig.text(x + .032, y, title, fontsize=9)


def row_axis(ax, labels=True):
    ax.set_ylim(3.53, -.53)
    ax.set_yticks(range(4), NAMES if labels else [""] * 4)
    ax.tick_params(axis="y", length=0, pad=4)
    for spine in ax.spines.values():
        spine.set_visible(False)


def outcomes_panel(fig, outcomes):
    heading(fig, .008, .956, "A", f"Best hit per query (n = {QUERY_COUNT:,})")
    bars = fig.add_axes([.107, .731, .335, .167])
    table = fig.add_axes([.463, .731, .529, .167])
    row_axis(bars)
    row_axis(table, False)
    active = list(range(4))
    if any(outcomes[t, "PARMIK missing"] for t in TOOLS):
        active.append(4)
    table.set(xlim=(-.5, len(active) - .5), xticks=[])
    bars.set(xlim=(0, 100), xticks=[0, 50, 100], xticklabels=["0%", "50%", "100%"])
    bars.tick_params(axis="x", length=2, width=.5, pad=2, labelsize=7)
    for j in active:
        color, hatch = OUTCOME_STYLES[j]
        table.text(j, -1.07, HEADERS[j], ha="center", va="bottom")
        table.add_patch(Rectangle((j-.22, -.98), .44, .32, facecolor=color, edgecolor=INK,
                                  lw=.3, hatch=hatch, clip_on=False))
    for i, tool in enumerate(TOOLS):
        left = 0
        for j in active:
            n = outcomes[tool, RESULTS[j]]
            pct = 100 * n / QUERY_COUNT
            color, hatch = OUTCOME_STYLES[j]
            if n:
                bars.barh(i, pct, left=left, height=.66, color=color,
                          hatch=hatch, edgecolor=INK, linewidth=.3)
            if RESULTS[j] == "tied" and pct > 16:
                bars.text(left + pct/2, i, f"{pct:.1f}%", va="center", ha="center", fontsize=7)
            table.text(j, i, f"{n:,}", va="center", ha="center")
            left += pct


def lengths_panel(fig, lengths):
    heading(fig, .008, .632, "B", "Difference in best alignment length (bp)")
    ax = fig.add_axes([.107, .344, .885, .168])
    row_axis(ax)
    ax.set(xlim=(-.5, 10.5), xticks=[])
    labels = ["11+", "6–10", "3–5", "2", "1", "0", "1", "2", "3–5", "6–10", "11+"]
    for x, label in enumerate(labels):
        ax.text(x, -.61, label, va="bottom", ha="center")
    for start, end, title in [(0, 4, "Other tool longer"), (5, 5, "Equal"), (6, 10, "PARMIK longer")]:
        ax.plot([start-.45, end+.45], [-1.48, -1.48], clip_on=False, color=CHARCOAL, lw=.5)
        ax.text((start+end)/2, -1.63, title, va="bottom", ha="center")
    maximum = np.log1p(lengths.max())
    green = LinearSegmentedColormap.from_list("parmik_counts", ["white", "#38655B", "#042B25"])
    gray = np.array(to_rgb(CHARCOAL))
    for (y, x), count in np.ndenumerate(lengths):
        intensity = np.log1p(count) / maximum
        if x > 5:
            face = np.array(green(intensity)[:3])
        else:
            face = (1 - intensity) + intensity * gray
        ax.add_patch(Rectangle((x-.5, y-.5), 1, 1, facecolor=face, edgecolor="white", lw=.7))
        # Choose the higher-contrast text color for each cell, including in grayscale.
        linear = np.where(face <= .04045, face / 12.92, ((face + .055) / 1.055) ** 2.4)
        luminance = np.dot(linear, [.2126, .7152, .0722])
        ax.text(x, y, f"{count:,}", va="center", ha="center",
                color="white" if luminance < .179 else "black")


def reads_panel(fig, read_counts_by_tool):
    heading(fig, .008, .270, "C", "Best read when both tools find a hit")
    ax = fig.add_axes([.107, .047, .351, .167])
    totals = fig.add_axes([.465, .047, .074, .167])
    row_axis(ax)
    row_axis(totals, False)
    ax.set(xlim=(0, 100), xticks=[])
    totals.set(xlim=(0, 1), xticks=[])
    for x, label, color in [(2, "Shared", CHARCOAL), (51, "Different", LIGHT_GRAY)]:
        ax.plot(x, -.97, "s", markerfacecolor=color, markeredgecolor=INK, markeredgewidth=.3,
                markersize=5, clip_on=False)
        ax.text(x + 4, -.97, label, va="center")
    totals.text(.5, -.97, "Queries (n)", ha="center", va="center")
    for i, tool in enumerate(TOOLS):
        same = read_counts_by_tool[tool, "same"]
        total = same + read_counts_by_tool[tool, "different"]
        totals.text(.5, i, f"{total:,}", ha="center", va="center")
        if not total:
            continue
        pct = 100 * same / total
        ax.barh(i, pct, height=.68, color=CHARCOAL, edgecolor=INK, linewidth=.3)
        ax.barh(i, 100 - pct, left=pct, height=.68, color=LIGHT_GRAY, edgecolor=INK, linewidth=.3)
        for center, width, color in [(pct / 2, pct, "white"), ((100 + pct) / 2, 100 - pct, INK)]:
            if width >= 11:
                ax.text(center, i, f"{width:.1f}%", va="center", ha="center", fontsize=7, color=color)


def only_hits_panel(fig, parmik_only):
    heading(fig, .548, .270, "D", "PARMIK-only hit length (bp)")
    ax = fig.add_axes([.656, .047, .329, .167])
    row_axis(ax)
    for i, tool in enumerate(TOOLS):
        bins = parmik_only[tool]
        if not bins:
            ax.text(.025, i, "No hits", transform=ax.get_yaxis_transform(), va="center")
            continue
        bp = sorted(bins)
        cumulative = np.cumsum([bins[k] for k in bp])
        # Use the two central observations for even-sized groups.
        middle = (cumulative[-1] - 1) / 2
        median = np.mean([bp[np.searchsorted(cumulative, index, side="right")]
                          for index in (np.floor(middle), np.ceil(middle))])
        ax.hlines(i, bp[0], bp[-1], color=CHARCOAL, lw=.8)
        ax.vlines([bp[0], bp[-1]], i-.17, i+.17, color=CHARCOAL, lw=.8)
        ax.plot(median, i, "o", ms=3.7, color=TEAL)
        ax.annotate(f"{median:g}", (median, i), xytext=(3, 2), textcoords="offset points", fontsize=7)
    ax.set_xlim(left=0)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, linewidth=.4)
    ax.tick_params(axis="x", length=0, pad=1, labelsize=7)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", type=Path, default=RESULTS_DIR / "figure_6_counts.tsv")
    parser.add_argument("--output", type=Path, default=RESULTS_DIR / "bestmatchperquery.pdf")
    args = parser.parse_args()
    counts = read_counts(args.counts)
    outcomes, read_counts_by_tool, lengths, parmik_only = summarize(counts)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "pdf.fonttype": 42,
                         "hatch.linewidth": .45, "text.color": INK, "ytick.color": INK})
    fig = plt.figure(figsize=(7, 3.65), facecolor="white")
    outcomes_panel(fig, outcomes)
    lengths_panel(fig, lengths)
    reads_panel(fig, read_counts_by_tool)
    only_hits_panel(fig, parmik_only)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, metadata={"Title": "Best match per query"})
    plt.close(fig)
    print(args.output)


if __name__ == "__main__":
    main()

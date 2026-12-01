"""Draw Figure 7 from the published polishing example and historical sensitivity tables."""
import argparse
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
import numpy as np


DATA = Path(__file__).resolve().parents[2] / "figure-results/figure7"
TEAL, INK = "#28665F", "#222222"
EXAMPLE_BOX = (.672, .598, .325, .310)  # Upper-right cell in figure coordinates.


def polishing_panels(fig, scatter, heat, data):
    before, after, n = np.loadtxt(data / "polishing-lengths.tsv", dtype=np.int64).T
    for mask, color in ((after > before, TEAL), (after < before, INK)):
        scatter.scatter(before[mask], after[mask], s=.8, color=color, linewidths=0)
    limit = max(before.max(), after.max())
    scatter.plot([0, limit], [0, limit], "--", lw=.6, color="#747474")
    scatter.text(.04, .96, f"Longer\n{n[after > before].sum():,}", transform=scatter.transAxes,
                 color=TEAL, va="top", fontsize=7.5)
    scatter.text(.96, .05, f"Shorter   {n[after < before].sum():,}", transform=scatter.transAxes,
                 ha="right", fontsize=7.5)
    scatter.set(xlim=(0, 155), ylim=(0, 155), xticks=[0, 30, 60, 90, 120, 150],
                yticks=[0, 30, 60, 90, 120, 150], xlabel="Alignment (bp)", ylabel="Alignment+Polishing (bp)")

    # The manuscript bins starting length horizontally and length gained vertically.
    starts = [10, 30, 60, 100, 130, 160]
    gains = [0, 1, 10, 30, 60, 100]
    bins = np.histogram2d(after - before, before, bins=(gains, starts), weights=n)[0]
    if bins.sum() != n.sum():
        raise ValueError("Polishing heatmap bins do not account for every alignment")
    cmap = LinearSegmentedColormap.from_list("polishing", ["#F5F8F7", "#AACCC4", TEAL])
    colors = heat.pcolormesh(bins, cmap=cmap, edgecolors="white", linewidth=.45)
    for (row, col), count in np.ndenumerate(bins):
        label = (f"{count / 1e6:.3g}M" if count >= 1e6 else
                 f"{count / 1e3:.3g}k" if count >= 1e3 else str(int(count)))
        heat.text(col + .5, row + .5, label, va="center", ha="center", fontsize=6.5,
                  color="white" if colors.norm(count) > .75 else INK)
    heat.set(xticks=np.arange(5) + .5, yticks=np.arange(5) + .5, xlabel="Alignment (bp)",
             ylabel="Polishing Improvement (bp)",
             xticklabels=["10–29", "30–59", "60–99", "100–129", "130–159"],
             yticklabels=["0", "1–9", "10–29", "30–59", "60–99"])
    heat.tick_params(length=0, labelsize=6.5, pad=2)
    plt.setp(heat.get_xticklabels(), rotation=30, ha="right", rotation_mode="anchor")
    heat.spines[:].set_visible(False)
    cb = fig.colorbar(colors, cax=heat.inset_axes([1.025, 0, .045, 1]), ticks=[0, 1e7, 2e7])
    cb.ax.set_yticklabels(["0", "10M", "20M"])
    cb.ax.tick_params(labelsize=6, length=1.5, width=.5, pad=1)
    cb.outline.set_visible(False)


def sensitivity(ax, data, name, xlabel):
    x, fn, minutes = np.loadtxt(data / f"{name}.tsv", dtype=np.int64).T
    time_ax = ax.twinx()
    time_ax.spines[["top", "left", "bottom"]].set_visible(False)
    time_ax.spines["right"].set_linewidth(.6)
    exponent = 7 if name == "ikt" else 8  # Count scales in the manuscript panels.
    ax.plot(x, fn / 10**exponent, "-o", color=TEAL, lw=1.2, ms=3.4)
    time_ax.plot(x, minutes, "--x", color="#505050", lw=1, ms=4, mew=.9)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(rf"No. of false negatives ($\times 10^{exponent}$)",
                  color=TEAL, fontsize=7.2, labelpad=2)
    time_ax.set_ylabel("Execution time (minutes)", color="#505050", fontsize=7.2, labelpad=2)
    ax.tick_params(axis="y", colors=TEAL)
    time_ax.tick_params(length=2.5, width=.6, pad=2, labelsize=7, colors="#505050")
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    time_ax.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
    if name == "ikt":
        # 110,000 is the plotting coordinate assigned to the unfiltered run in the source.
        ax.set_xticks([2000, 50000, x[-1]], ["2k", "50k", "All"])
    else:
        ax.set_xticks(x)


def draw(data):
    fig = plt.figure(figsize=(7.2, 4.05))
    scatter = fig.add_axes([.077, .598, .235, .310])
    heat = fig.add_axes([.409, .598, .213, .310])
    lower = [fig.add_axes([x, .120, .196, .290]) for x in (.079, .409, .739)]
    for ax in [scatter, *lower]:
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_linewidth(.6)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E2E2E2", linewidth=.45)
        ax.tick_params(length=2.5, width=.6, pad=2)
    polishing_panels(fig, scatter, heat, data)
    for ax, (name, label) in zip(lower, (("kmer-length", "K-mer Length"),
                                         ("ikt", "Inexpensive K-mer Threshold"),
                                         ("shared-kmers", "Minimum No. of Shared K-mers"))):
        sensitivity(ax, data, name, label)
    boxes = [scatter.get_position().bounds, heat.get_position().bounds, EXAMPLE_BOX]
    boxes.extend(ax.get_position().bounds for ax in lower)
    for letter, (x, y, _, h) in zip("ABCDEF", boxes):
        fig.text(x, y + h + .027, letter, weight="bold", fontsize=10.5)
    return fig


def save_figure(fig, example, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        work = Path(tmp)
        fig.savefig(work / "plots.pdf")
        shutil.copyfile(example, work / "example.pdf")
        width, height = fig.get_size_inches() * 72
        x, y, w, h = np.array(EXAMPLE_BOX) * [width, height, width, height]
        (work / "figure.tex").write_text(
            "\\documentclass[border=0pt]{standalone}\n\\pdfminorversion=7\n\\usepackage{graphicx}\n"
            "\\begin{document}\n\\setlength{\\unitlength}{1bp}%\n"
            f"\\begin{{picture}}({width},{height})%\n"
            "\\put(0,0){\\includegraphics{plots.pdf}}%\n"
            f"\\put({x},{y}){{\\makebox({w},{h}){{\\includegraphics"
            f"[width={w}bp,height={h}bp,keepaspectratio]{{example.pdf}}}}}}%\n"
            "\\end{picture}\n\\end{document}\n"
        )
        build = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "figure.tex"],
                               cwd=work, capture_output=True, text=True)
        if build.returncode:
            raise RuntimeError(build.stdout[-2000:])
        (work / "figure.pdf").replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, default=DATA / "polishing_and_sensitivity.pdf")
    args = parser.parse_args()
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.6, "axes.labelsize": 8,
                         "pdf.fonttype": 42, "text.color": INK})
    fig = draw(args.data_dir)
    save_figure(fig, args.data_dir / "polishing-example.pdf", args.output)
    plt.close(fig)
    print(args.output)


if __name__ == "__main__":
    main()

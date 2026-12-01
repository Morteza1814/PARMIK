"""Typeset the published Clustal Omega alignment for Figure 4(c)."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


RESULTS = Path(__file__).resolve().parents[2] / "figure-results/figure4"
ALIGNMENT = RESULTS / "kmer-cluster-aligned.txt"
BASE_COLORS = {
    "A": ("#C6DBD6", "#183B37"),
    "C": ("#868686", "#131313"),
    "G": ("#28665F", "white"),
    "T": ("#E5E5E5", "#222222"),
}


def save_cluster(output, alignment=ALIGNMENT):
    rows = alignment.read_text().splitlines()
    if (len(rows) != 25 or any(len(row) != 21 or len(row.replace("-", "")) != 11
                               or set(row) - set("ACGT-") for row in rows)):
        raise ValueError(f"{alignment}: expected 25 aligned 11-mers in 21 columns using A/C/G/T and '-'")

    with plt.rc_context({"pdf.fonttype": 42}):
        fig = plt.figure(figsize=(3, 1.58), facecolor="white")
        ax = fig.add_axes([0, 0, 1, 1])
        ax.set(xlim=(0, len(rows[0])), ylim=(len(rows), 0))
        ax.set_axis_off()
        for r, row in enumerate(rows):
            for c, base in enumerate(row):
                ink = "#999999"
                if base != "-":
                    fill, ink = BASE_COLORS[base]
                    ax.add_patch(Rectangle((c, r), 1, 1, facecolor=fill,
                                           edgecolor="white", linewidth=.15))
                ax.text(c + .5, r + .5, base, color=ink, ha="center", va="center",
                        fontfamily="DejaVu Sans Mono", fontweight="bold", fontsize=5.0)
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, metadata={"Title": "Alignment of 25 frequent 11-mers"})
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESULTS / "kmer-cluster-themed.pdf")
    args = parser.parse_args()
    save_cluster(args.output)
    print(args.output)


if __name__ == "__main__":
    main()

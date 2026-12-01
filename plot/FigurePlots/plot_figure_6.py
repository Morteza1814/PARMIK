"""Reproduce manuscript Figure 6 for Wuhan-Hu-1 / SRR12432009 at PI 90%."""
import argparse
import csv
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS_DIR = REPO / "figure-results/figure6"
sys.path.insert(0, str(REPO / "experiments/figure4a"))
sys.path.insert(0, str(HERE.parent))
from figure4a_config import TOOLS, query_path
from run_comparisons import Comparison
from bestAlignStacked import plot_stacked_bar_chart

DATASET, QUERY = "SRR12432009", "NC_045512"
TOOLS_IN_STACK = ("BWA", "BLAST", "Bowtie", "minimap2")
STACK = [
    ("other missing", "-", "Other tool FN"),
    ("PARMIK missing", "-", "PARMIK FN"),
    ("other wins", "same", "Other tool > PARMIK (Same Read)"),
    ("other wins", "different", "Other tool > PARMIK (Different Read)"),
    ("PARMIK wins", "same", "PARMIK > Other tool (Same Read)"),
    ("PARMIK wins", "different", "PARMIK > Other tool (Different Read)"),
    ("tied", "same", "PARMIK = Other tool (Same Read)"),
    ("tied", "different", "PARMIK = Other tool (Different Read)"),
]
HISTOGRAMS = {
    # Last 10-bp bin and min/max nonzero bar heights in the manuscript.
    "BLAST": (50, 4, 3893), "BWA": (150, 1, 6984), "Bowtie": (80, 1, 4655),
}
STACK_PDF = "PARMIKvsBWAandBLAST_best_withBowtie.pdf"


def read_best(lines):
    hits = []
    for line in lines:
        length, edits, *reads = map(int, line.split())
        hits.append((length, edits, set(reads)))
    return hits


def scan_best(executable, tool, archive, size):
    with subprocess.Popen(["zstd", "-qdc", archive], stdout=subprocess.PIPE) as decoder:
        try:
            records = subprocess.check_output([executable, tool, str(size)], stdin=decoder.stdout)
        finally:
            decoder.stdout.close()
        if decoder.wait():
            raise RuntimeError(f"Could not decompress {archive}")
    hits = read_best(records.splitlines())
    if len(hits) != size:
        raise ValueError(f"Expected {size} query summaries from {archive}")
    return hits


def compare(tool, parmik, other):
    counts = Counter()
    for (pl, pe, pr), (ol, oe, other_reads) in zip(parmik, other, strict=True):
        if not pl and not ol:
            raise ValueError(f"Both tools missed a query: the manuscript has no category for this ({tool})")
        if not pl or not ol:
            result = "other missing" if pl else "PARMIK missing"
            read = "-"
        else:
            read = "different" if pr.isdisjoint(other_reads) else "same"
            if (pl, -pe) == (ol, -oe):
                result = "tied"
            elif (pl, -pe) > (ol, -oe):
                result = "PARMIK wins"
            else:
                result = "other wins"
        # A quality-only win has a 0-bp length difference. For a missing hit,
        # this is the other tool's actual alignment length.
        counts[tool, result, read, abs(pl - ol)] += 1
    return counts


def build_counts(work, queries=query_path(QUERY), archive_dir=None):
    with queries.open() as source:
        query_ids = [int(line.split()[0].rsplit(".", 1)[-1]) for line in source if line.startswith(">")]
    if sorted(query_ids) != list(range(len(query_ids))) or not query_ids:
        raise ValueError("Figure 6 expects consecutive zero-based query IDs")
    exe = work / "best_hits"
    subprocess.run(["g++", "-std=c++20", "-O2", HERE / "figure6_best_hits.cpp", "-o", exe], check=True)
    def archive(key):
        return Comparison(DATASET, QUERY, 90, key, 8).archive()
    sources = {"BLAST": archive("blast"), "Bowtie": archive("bowtie2"), "minimap2": archive("minimap2"),
               "BWA": TOOLS / "bwa" / DATASET / QUERY / "figure6-bwa-0.7.19-seeds/bwa-k11.sam.zst"}
    parmik_path = archive("parmik-m4")
    if archive_dir is not None:
        parmik_path = archive_dir / parmik_path.name
        sources = {tool: archive_dir / path.name for tool, path in sources.items()}
    parmik = scan_best(exe, "PARMIK", parmik_path, len(query_ids))
    counts = Counter()
    for tool, path in sources.items():
        counts.update(compare(tool, parmik, scan_best(exe, tool, path, len(query_ids))))
    return counts


def read_counts(path):
    counts = Counter()
    with path.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            key = row["tool"], row["outcome"], row["read"], int(row["bp"])
            if key in counts or int(row["queries"]) <= 0 or key[3] < 0:
                raise ValueError(f"Invalid or duplicate Figure 6 bin: {key}")
            counts[key] = int(row["queries"])
    return counts


def draw_histogram(tool, counts, path):
    historical = HISTOGRAMS.get(tool)
    last = historical[0] if historical else 0
    bins = Counter()
    for (name, result, read, bp), count in counts.items():
        if name == tool and result in ("other missing", "PARMIK wins", "other wins"):
            bins[result, read, bp // 10] += count
            last = max(last, bp)
    slots = np.arange(last // 10 + 1)
    fig, ax = plt.subplots(figsize=(16, 8))
    series = [
        ("PARMIK wins", "same", "dodgerblue", f"PARMIK > {tool} (same read)"),
        ("PARMIK wins", "different", "darkorange", f"PARMIK > {tool} (different read)"),
        ("other wins", "same", "black", f"{tool} > PARMIK (same read)"),
        ("other wins", "different", "grey", f"{tool} > PARMIK (different read)"),
        ("other missing", "-", "green", f"PARMIK best aln size ({tool} FN)"),
    ]
    for i, (outcome, read, color, label) in enumerate(series):
        ax.bar(slots + i * .15, [bins[outcome, read, n] for n in slots], width=.15, color=color, label=label)
    ax.set_yscale("log")
    # Preserve the original log range, expanding only if needed for a new bar.
    if historical:
        _, old_min, old_max = historical
        margin = (old_max / old_min) ** .05
        low, high = ax.get_ylim()
        ax.set_ylim(min(low, old_min / margin), max(high, old_max * margin))
    ax.set_xticks(slots + .30, [f"[{10*n}-{10*n+9}]" for n in slots],
                  rotation=0 if tool in ("BLAST", "minimap2") else 45, fontsize=22)
    ax.tick_params(axis="y", labelsize=22)
    ax.set_xlabel("Number of Base Pairs (Ranges)", fontsize=28)
    ax.set_ylabel("Count (Log Scale)", fontsize=28)
    ax.legend(loc="upper right", fontsize=24)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def outcome_totals(counts):
    totals = Counter()
    valid = {(outcome, read) for outcome, read, _ in STACK}
    for (tool, result, read, bp), n in counts.items():
        if tool not in TOOLS_IN_STACK or (result, read) not in valid or (result == "tied" and bp):
            raise ValueError(f"Invalid Figure 6 category: {(tool, result, read, bp)}")
        totals[tool, result, read] += n
    for tool in TOOLS_IN_STACK:
        if sum(totals[tool, result, read] for result, read, _ in STACK) != 29754:
            raise ValueError(f"Incomplete Figure 6 query totals for {tool}")
    return totals


def render(counts, work):
    totals = outcome_totals(counts)
    for tool in TOOLS_IN_STACK:
        draw_histogram(tool, counts, work / f"cmp_parmik_{tool.lower()}.pdf")
    stacked = work / "stack.txt"
    with stacked.open("w") as file:
        for result, read, label in STACK:
            print(f'"{label}"', *(totals[tool, result, read] for tool in TOOLS_IN_STACK), file=file)
    # A zero-height last segment can make Matplotlib clip off the 30K tick.
    plot_stacked_bar_chart(stacked, work / STACK_PDF, tools=TOOLS_IN_STACK,
                           legend_location="lower center", legend_anchor=(.5, 1),
                           legend_columns=2, y_max=29754 * 1.05)

    # Original panel placements, widths and label baselines from manuscript page 14, in PDF points.
    panels = [
        ("a", "cmp_parmik_blast.pdf", 38.728, 530.311, 266.54, 165.052, 516.443),
        ("b", "cmp_parmik_bwa.pdf", 317.827, 530.311, 255.44, 438.349, 516.443),
        ("c", "cmp_parmik_bowtie.pdf", 33.178, 371.621, 266.54, 159.502, 357.753),
        ("d", "cmp_parmik_minimap2.pdf", 312.277, 371.621, 266.54, 438.349, 357.753),
        ("e", STACK_PDF, 172.730, 212.931, 266.54, 299.054, 199.063),
    ]
    with (work / "figure_6.tex").open("w") as file:
        print(r"\documentclass{standalone}\usepackage{graphicx,times}\begin{document}", file=file)
        print(r"\setlength{\unitlength}{1bp}\fontsize{9}{10}\selectfont\begin{picture}(550,471)(31,195)", file=file)
        for letter, name, x, y, width, lx, ly in panels:
            print(rf"\put({x},{y}){{\includegraphics[width={width}bp]{{{name}}}}}%", file=file)
            print(rf"\put({lx},{ly}){{({letter})}}%", file=file)
        print(r"\end{picture}\end{document}", file=file)
    latex = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "figure_6.tex"],
                           cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if latex.returncode:
        raise RuntimeError(f"Could not assemble Figure 6:\n{latex.stdout[-1500:]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=RESULTS_DIR)
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--counts", type=Path, help="redraw using the saved Figure 6 counts TSV")
    inputs.add_argument("--archive-dir", type=Path, help="directory containing the five compressed alignments")
    parser.add_argument("--queries", type=Path, default=query_path(QUERY), help="processed query FASTA for the alignments")
    parser.add_argument("--counts-only", action="store_true", help="write the validated counts and skip the five-panel PDF")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_dir) as tmp:
        work = Path(tmp).resolve()
        counts = read_counts(args.counts) if args.counts else build_counts(work, args.queries, args.archive_dir)
        if args.counts_only:
            outcome_totals(counts)
        else:
            render(counts, work)
        counts_file = work / "figure_6_counts.tsv"
        with counts_file.open("w") as file:
            table = csv.writer(file, delimiter="\t", lineterminator="\n")
            table.writerow(["tool", "outcome", "read", "bp", "queries"])
            for key, count in sorted(counts.items()):
                table.writerow([*key, count])
        for path in [*work.glob("*.pdf"), counts_file]:
            path.replace(args.output_dir / path.name)
    print(args.output_dir / ("figure_6_counts.tsv" if args.counts_only else "figure_6.pdf"))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Compare completed eight-core alignments against the saved baseline."""
import argparse
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT = Path(__file__).resolve()
sys.path.insert(0, str(SCRIPT.parents[1] / "figure4a"))
from figure4a_config import REPO, positive_int
from run_comparisons import COMPARISON_MEMORY, Comparison, check_input, compare, complete

DATASET, QUERY = "SRR12432009", "NC_045512"
ALIGNMENT_CORES, PI = 8, 90
PLOTTER = REPO / "plot/FigurePlots/recall_PARMIK_BLAST_fig3.py"
PLOT_PYTHON = REPO / ".venv-plot-miniforge/bin/python3"
ALIGNERS = {"parmik": "parmik-m4", "blast": "blast", "bowtie": "bowtie2", "minimap2": "minimap2"}


def figure3_task(label):
    return Comparison(DATASET, QUERY, PI, ALIGNERS[label], ALIGNMENT_CORES)


def plot(reports, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as stage:
        stage = Path(stage)
        # The plotter accepts a subset of tools. Figure 3 needs these exact four.
        for tool in ALIGNERS:
            path = reports / f"cmp_Baseline_{tool}_BaselineRecallByThreshold.txt"
            if not path.is_file() or not path.stat().st_size:
                raise RuntimeError(f"Missing or empty {tool} threshold report: {path}")
            (stage / path.name).symlink_to(path)
        figure = stage / output.name
        subprocess.run([PLOT_PYTHON, PLOTTER, stage, "--output", figure], check=True,
                       env={**os.environ, "MPLBACKEND": "Agg", "MPLCONFIGDIR": str(stage)})
        table = figure.with_name(figure.stem + "_recall.txt")
        table.replace(output.parent / table.name)
        figure.replace(output)
        print(f"Saved {output}, {output.parent / table.name} and reports in {reports}", flush=True)


def schedule(worker, reports, cores, memory, submit):
    log = reports / f"cmp_{worker}-%j.out"
    cmd = ["sbatch", "--parsable", "--job-name=cmp_" + worker, "--partition=cpu", "--ntasks=1",
           f"--cpus-per-task={cores}", f"--mem={memory}", "--time=2-00:00:00",
           f"--output={log}", f"--error={log}"]
    step = ["/usr/bin/python3", "-Bu", str(SCRIPT), "--run", worker, "--cores", str(cores)]
    cmd += ["--wrap=exec " + shlex.join(step)]
    print(shlex.join(cmd), flush=True)
    if not submit:
        return
    reply = subprocess.check_output(cmd, text=True).strip()
    job = reply.split(";")[0]
    if not job.isdecimal():
        raise RuntimeError(f"Could not read the Slurm job ID for {worker}: {reply!r}")
    print(f"Submitted {worker} job {job}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__ + " The default action previews the jobs.")
    parser.add_argument("--output", type=Path, default=REPO / "figure-results/figure3/figure_3_8core.png",
                        help="destination for the .png or .pdf when plotting")
    parser.add_argument("--tools", nargs="+", choices=ALIGNERS, default=list(ALIGNERS),
                        help="tools to check for completed alignments (default: all four)")
    parser.add_argument("--cores", type=positive_int, default=8, help="comparison threads (default 8)")
    parser.add_argument("--memory", default=COMPARISON_MEMORY, help=f"memory per comparator job (default {COMPARISON_MEMORY})")
    # Accept the previous command line. Ready comparisons now always run as independent jobs.
    parser.add_argument("--parallel", action="store_true", help=argparse.SUPPRESS)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--submit", action="store_true", help="submit the displayed jobs to Slurm")
    mode.add_argument("--plot-only", action="store_true", help="draw the figure locally from four completed reports")
    mode.add_argument("--run", nargs="?", const="all", choices=["all", *ALIGNERS, "plot"], help=argparse.SUPPRESS)
    args = parser.parse_args()
    output = args.output.expanduser().resolve()
    if output.suffix.lower() not in (".pdf", ".png"):
        parser.error("--output must end in .png or .pdf")
    reports = figure3_task("parmik").report().parent
    if args.plot_only:
        plot(reports, output)
        return
    if args.run:
        if args.run != "plot":
            for tool in (ALIGNERS if args.run == "all" else [args.run]):
                compare(figure3_task(tool), args.cores)
        if args.run in ("all", "plot"):
            plot(reports, output)
        return

    ready = []
    for tool in args.tools:
        task = figure3_task(tool)
        if complete(task.report()):
            print(f"{tool}: already complete, {task.report()}")
        elif (task.spec.result_dir() / "completed-job").is_file():
            print(f"{tool}: ready, {check_input(task)}")
            ready.append(tool)
        else:
            print(f"{tool}: waiting for alignment, {task.archive()}")
    print(f"Comparison reports: {reports}", flush=True)
    if not ready:
        print("No selected alignments are ready.")
        return
    if args.submit:
        reports.mkdir(parents=True, exist_ok=True)
    for tool in ready:
        schedule(tool, reports, args.cores, args.memory, args.submit)


if __name__ == "__main__":
    main()

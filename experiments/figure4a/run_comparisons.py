#!/usr/bin/env python3
"""Preview or submit baseline comparisons for saved alignments, including historical PARMIK variants."""
import argparse
import fcntl
import os
import shlex
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from itertools import product
from pathlib import Path

from figure4a_config import (ALIGN_CORES, ALIGN_TOOLS, PENALTIES, QUERY_SETS, READ_LIMITS, REPO, TOOLS,
                             add_selection, index_dir, positive_int, query_path, reads_path, selection)
from run_alignments import Alignment, alignment, experiment_folder, identity

sys.path.insert(0, str(REPO / "plot/FigurePlots"))
from baseline_counts import read_baseline_counts

COMPARISONS = TOOLS / "comparison"
PANEL_PI = (85, 90, 95)
COMPARISON_MEMORY = "192G"
SCRIPT = Path(__file__).resolve()
HISTORICAL_PARMIK = {"IKT5000_SC1": (5000, 1), "IKT0_SC0": (0, 0), "IKT5000_SC0": (5000, 0)}


@dataclass(frozen=True)
class Comparison:
    dataset: str
    query: str
    pi: int
    tool: str
    align_cores: int = ALIGN_CORES
    variant: str = ""

    @property
    def settings(self):
        return HISTORICAL_PARMIK[self.variant] if self.variant else (0, 1)

    @property
    def label(self):
        return {"bowtie2": "bowtie", "parmik-m4": "parmik", "parmik-m7": "parmik"}.get(self.tool, self.tool)

    @property
    def m(self):
        return 7 if self.tool == "parmik-m7" else 4

    @property
    def spec(self):
        pi = None if self.tool in ("bowtie2", "minimap2") else self.pi
        return Alignment(self.tool, self.dataset, self.query, self.align_cores, pi)

    @property
    def key(self):
        key = f"{self.dataset}/{self.query}/{self.pi}/{self.tool}"
        return f"{key}/{self.variant}" if self.variant else key

    def report(self, root=COMPARISONS):
        folder = experiment_folder(self.pi, self.m, self.align_cores, *self.settings)
        return root / self.dataset / self.query / folder / f"cmp_Baseline_{self.label}_BaselineRecallByThreshold.txt"

    def archive(self):
        _, raw, _ = alignment(self.spec, Path("."))
        return self.spec.result_dir() / (raw.name + ".zst")


def complete(path):
    if not path.exists():
        return False
    counts = read_baseline_counts(path)
    # The comparator emits 1..max(255, contig size + 19) for these 150-bp runs.
    if min(counts) != 1 or max(counts) != 255:
        raise ValueError(f"{path}: incomplete threshold report (expected R=1..255)")
    return True


def check_input(task):
    if task.variant:
        source = (TOOLS / "parmik/IK_SSW_PF" / task.dataset / task.query /
                  task.report().parent.name / "parmikAln.txt")
        for candidate in (source, source.with_suffix(".txt.zst")):
            if candidate.is_file() and candidate.stat().st_size:
                return candidate
        raise FileNotFoundError(f"Missing saved PARMIK alignment: {source}")
    source = task.archive()
    if not (source.parent / "completed-job").is_file() or not source.is_file() or not source.stat().st_size:
        raise FileNotFoundError(f"Missing completed alignment: {source}")
    return source


def compare(task, cores, executable=REPO / "src/parmik"):
    report = task.report()
    report.parent.mkdir(parents=True, exist_ok=True)
    with (report.parent / f".{task.label}.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if complete(report):
            print("Already complete:", report, flush=True)
            return
        source = check_input(task)
        with tempfile.TemporaryDirectory(dir=report.parent, prefix=".work-") as work:
            stage = Path(work)
            ikt, sc = task.settings
            native_pi = int((task.pi / 100.0) * 100)
            experiment = stage / experiment_folder(native_pi, task.m, task.align_cores, ikt, sc)
            experiment.mkdir()
            if task.variant:
                raw = experiment / "parmikAln.txt"  # Mode 4 opens this exact path for PARMIK.
                index = TOOLS / "parmik/CK_INDEX" / task.dataset
            else:
                _, raw, _ = alignment(task.spec, stage)
                index = index_dir("parmik", task.dataset)
            print(f"{task.key} input: {source} -> {raw}", flush=True)
            if source.suffix == ".zst":
                subprocess.run(["zstd", "-qd", source, "-o", raw], check=True)
            else:
                raw.symlink_to(source)
            command = [executable, "-a", "4", "-l", task.label, "-s", "48", "-c", "150",
                       "-m", str(10 + task.m), "-t", str(ikt), "-k", "11", "-d", str(task.pi),
                       "-w", str(task.align_cores), "-i", str(READ_LIMITS[task.dataset]), "-j", "30000", "-x",
                       "--comparison-threads", str(cores), "--comparison-summary-only",
                       "-r", reads_path(task.dataset), "-q", query_path(task.query), "-p", PENALTIES,
                       "-f", str(index) + "/", "-z",
                       TOOLS / "baseline_ssw" / task.dataset / task.query, "-b", raw, "-o", stage]
            if sc == 0:
                command.append("-u")
            print(shlex.join(map(str, command)), flush=True)
            subprocess.run(["/usr/bin/time", "-f", "comparison_peak_rss_kib=%M", *command], cwd=stage, check=True)
            counts = experiment / report.name
            if not complete(counts):
                raise RuntimeError(f"Missing corrected counts: {counts}")
            if task.variant:
                reference = Comparison(task.dataset, task.query, task.pi, "parmik-m4").report()
                if reference.is_file():
                    expected = read_baseline_counts(reference)
                    observed = read_baseline_counts(counts)
                    if expected.keys() != observed.keys() or any(sum(pair) != sum(expected[r])
                                                                for r, pair in observed.items()):
                        raise ValueError(f"Eligible baseline counts differ from {reference}")
            # Publish the validated threshold report last so a retry can detect completion.
            for output in experiment.glob(f"cmp_Baseline_{task.label}*.txt"):
                if output != counts:
                    output.replace(report.parent / output.name)
            counts.replace(report)
            print("Saved", report, flush=True)


def array_worker(manifest, cores, executable):
    index = int(os.environ["SLURM_ARRAY_TASK_ID"])
    dataset, query, pi, tool, align_cores, *variant = manifest.read_text().splitlines()[index].split("\t")
    # Slurm's allocation can grow or shrink after the array was submitted.
    allocated = int(os.environ.get("SLURM_CPUS_PER_TASK", cores))
    workers = min(allocated, len(os.sched_getaffinity(0)))
    compare(Comparison(dataset, query, int(pi), tool, int(align_cores), *variant), workers, executable)


def main():
    parser = argparse.ArgumentParser(description=__doc__ + " The default action is a preview.")
    add_selection(parser, "datasets", READ_LIMITS, ["all"])
    add_selection(parser, "queries", QUERY_SETS, ["all"])
    inputs = parser.add_mutually_exclusive_group()
    add_selection(inputs, "tools", ALIGN_TOOLS, ["all"])
    inputs.add_argument("--historical-parmik", nargs="+", choices=HISTORICAL_PARMIK,
                        help="compare saved one-core PARMIK M=4 alignments (default PI 90)")
    parser.add_argument("--pi", nargs="+", type=identity)
    parser.add_argument("--alignment-cores", type=positive_int,
                        help="cores used to generate the alignments (default 8, historical 1)")
    parser.add_argument("--executable", type=Path, default=REPO / "src/parmik", help="comparator executable for this run")
    parser.add_argument("--cores", type=positive_int, default=8, help="comparison workers per job")
    parser.add_argument("--memory", default=COMPARISON_MEMORY, help="Slurm memory limit per job")
    parser.add_argument("--partitions", default="cpu,gpu", help="Slurm partitions eligible for CPU-only comparison")
    parser.add_argument("--afterok", type=positive_int, nargs="+", help="wait for all of these Slurm jobs to succeed")
    parser.add_argument("--concurrent", type=positive_int, default=2, help="maximum simultaneous tasks in this array")
    parser.add_argument("--skip", action="append", default=[], metavar="DATASET/QUERY/PI/TOOL",
                        help="exclude a comparison already scheduled separately (repeatable)")
    parser.add_argument("--submit", action="store_true")
    parser.add_argument("--worker-manifest", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker_manifest:
        array_worker(args.worker_manifest, args.cores, args.executable)
        return
    try:
        datasets = selection(args.datasets, READ_LIMITS)
        queries = selection(args.queries, QUERY_SETS)
        tools = selection(args.tools, ALIGN_TOOLS)
        pis = list(dict.fromkeys(args.pi or ([90] if args.historical_parmik else PANEL_PI)))
        if min(pis) < 85:
            raise ValueError("The saved baseline starts at PI 85%; select a PI of 85 or higher")
        if args.historical_parmik:
            if args.alignment_cores not in (None, 1):
                raise ValueError("Historical PARMIK variants use one-core alignment files")
            tasks = [Comparison(d, q, pi, "parmik-m4", 1, variant) for d, q, pi, variant in
                     product(datasets, queries, pis, dict.fromkeys(args.historical_parmik))]
        else:
            tasks = [Comparison(d, q, pi, tool, args.alignment_cores or ALIGN_CORES)
                     for d, q, pi, tool in product(datasets, queries, pis, tools)]
        unknown = set(args.skip) - {t.key for t in tasks}
        if unknown:
            raise ValueError(f"Skip does not match a selected comparison: {sorted(unknown)}")
        pending = []
        for task in tasks:
            if task.key not in args.skip and not complete(task.report()):
                source = check_input(task)
                pending.append(task)
                print(f"{task.key}: {source} -> {task.report()}" if task.variant else task.key)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"{len(pending)} comparisons to run; {args.cores} workers, {args.memory} per job, "
          f"at most {args.concurrent} concurrent.", flush=True)
    if not args.submit or not pending:
        return
    jobs = COMPARISONS / "jobs"
    jobs.mkdir(parents=True, exist_ok=True)
    batch = Path(tempfile.mkdtemp(dir=jobs, prefix="array-"))
    manifest = batch / "tasks.tsv"
    manifest.write_text("".join("\t".join(filter(None, (t.dataset, t.query, str(t.pi), t.tool,
                                                       str(t.align_cores), t.variant))) + "\n" for t in pending))
    worker = ["/usr/bin/python3", "-Bu", str(SCRIPT), "--worker-manifest", str(manifest),
              "--cores", str(args.cores), "--executable", str(args.executable.resolve())]
    log = str(batch / "cmp-%A_%a.out")
    dependency = (["--dependency=afterok:" + ":".join(map(str, args.afterok)), "--kill-on-invalid-dep=yes"]
                  if args.afterok else [])
    job_name = "cmp_parmik" if args.historical_parmik else "cmp_figure4a"
    job = subprocess.check_output(["sbatch", "--parsable", "--job-name=" + job_name, "--partition=" + args.partitions,
                                   *dependency,
                                   "--ntasks=1", f"--cpus-per-task={args.cores}", f"--mem={args.memory}",
                                   "--time=2-00:00:00", f"--array=0-{len(pending)-1}%{args.concurrent}",
                                   "--output=" + log, "--error=" + log, "--wrap=exec " + shlex.join(worker)],
                                  text=True).strip()
    (batch / "submitted-job").write_text(job + "\n")
    print(f"Submitted array {job}; task list and logs: {batch}", flush=True)


if __name__ == "__main__":
    main()

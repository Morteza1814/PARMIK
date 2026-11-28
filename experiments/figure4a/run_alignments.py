#!/usr/bin/env python3
"""Preview or submit Figure 4(a) alignments for the selected dataset pairs."""
from __future__ import annotations

import argparse
import os
import shlex
import shutil
import socket
import subprocess
import tempfile
import time
from dataclasses import dataclass
from itertools import product
from pathlib import Path

from figure4a_config import (
    ALIGN_CORES, ALIGN_DATASETS, ALIGN_MEMORY, ALIGN_QUERIES, ALIGN_TIME_LIMIT, ALIGN_TOOLS,
    BLAST_BIN, BOWTIE_BIN, MINIMAP_BIN, BUILDS, PENALTIES, PERCENT_IDENTITIES, QUERY_SETS, READ_LIMITS, REPO, TOOLS,
    add_selection, bind_cores, index_dir, placement, positive_int, query_path, reads_path,
    selection, submit_once,
)

SCRIPT = Path(__file__).resolve()


@dataclass(frozen=True)
class Alignment:
    tool: str
    dataset: str
    query: str
    cores: int
    pi: int | None  # Bowtie 2 and minimap2 produce one shared alignment for all PIs.

    @property
    def index_tool(self):
        return self.tool.split("-")[0]

    def result_dir(self, tools_root=TOOLS):
        pair = Path(self.dataset, self.query)
        name = f"figure4a-{self.cores}core-{BUILDS[self.index_tool]}"
        if self.tool == "bowtie2":
            # The original version-only directories hold the relaxed C,20,0 run records.
            name += "-default-score"
        # Keep the pilot's existing directory names for its 8-core PI=90 results.
        pilot = (self.dataset, self.query, self.cores, self.pi) == ("SRR12432009", "NC_045512", 8, 90)
        if self.pi is not None and not pilot:
            name += f"-PI{self.pi}"
        if self.index_tool == "parmik":
            return tools_root / "parmik/IK_SSW_PF" / pair / name / self.tool.split("-")[1].upper()
        return tools_root / self.tool / pair / name


def identity(text):
    value = positive_int(text)
    if value > 100:
        raise argparse.ArgumentTypeError("percentage identity must be in 1..100")
    return value


def experiment_folder(pi, m, cores, ikt=0, sc=1):
    return f"IKT{ikt}_K11_PI{pi}_M{m}_T{cores}_SC{sc}_P_{PENALTIES.name}"


def alignment(spec, work):
    """Return the command, expected raw file, and whether the aligner writes it on stdout."""
    reads = reads_path(spec.dataset)
    queries = query_path(spec.query)
    idx = index_dir(spec.index_tool, spec.dataset)
    if spec.index_tool == "parmik":
        m = {"parmik-m4": 4, "parmik-m7": 7}[spec.tool]
        # Match the floor used for PI in the native executable's working directory.
        raw = work / experiment_folder(int((spec.pi / 100.0) * 100), m, spec.cores) / "parmikAln.txt"
        args = [REPO / "src/parmik", "-a", "1", "-s", "48", "-c", "150", "-t", "0", "-k", "11",
                "-w", spec.cores, "-i", READ_LIMITS[spec.dataset], "-j", "30000", "-r", reads, "-q", queries,
                "-p", PENALTIES, "-o", work, "-f", str(idx) + "/", "-m", 10 + m, "-d", spec.pi, "-x"]
    elif spec.tool == "blast":
        raw = work / "blast.tsv"
        args = [BLAST_BIN / "blastn", "-task", "megablast", "-word_size", "11",
                "-dust", "yes", "-perc_identity", spec.pi, "-evalue", "10", "-max_target_seqs", "50000000",
                "-strand", "both", "-num_threads", spec.cores, "-db", idx / "blastIndex", "-query", queries,
                "-out", raw, "-outfmt",
                "6 qseqid sseqid qstart qend sstart send length mismatch sstrand qseq sseq pident gaps evalue"]
    elif spec.tool == "bowtie2":
        raw = work / "bowtie2.sam"
        args = [BOWTIE_BIN / "bowtie2", "-p", spec.cores, "-f", "-a", "-L", "11",
                "--local", "-x", idx / spec.dataset, "-U", queries, "-S", raw]
    elif spec.tool == "minimap2":
        raw = work / "minimap2.sam"
        args = [MINIMAP_BIN, "-t", spec.cores, "-a", "-k", "11", "-w", "5",
                "-N", "200000", "-p", "0.1", "-U", "0", "-f", "0.0002", "--frag=yes", "-A", "2", "-B", "8",
                "-O", "12,32", "-E", "2,1", "-r", "100", "-n", "2", "-m", "15", "-s", "20", "-g", "100",
                "-2", "-K", "50m", "--heap-sort=yes", "--secondary=yes", idx / (spec.dataset + "_reads_k11_w5.mmi"),
                queries]
    else:
        raise ValueError(spec.tool)
    return list(map(str, args)), raw, spec.tool == "minimap2"


def run(spec):
    bind_cores(spec.cores)
    dest = spec.result_dir()
    job = os.environ["SLURM_JOB_ID"]
    # Bowtie's uncompressed SAM can exceed a compute node's local scratch capacity.
    work = Path(tempfile.mkdtemp(prefix=f"figure4a-{job}-", dir=dest if spec.tool == "bowtie2" else "/tmp"))
    cmd, raw, redirect = alignment(spec, work)
    archive = dest / (raw.name + ".zst")
    partial = dest / (archive.name + ".partial-" + job)
    print(shlex.join(cmd) + (" > " + str(raw) if redirect else ""), flush=True)
    perf = dest / f"performance-{job}.txt"
    timed = ["/usr/bin/time", "-v", "-o", str(perf), *cmd]
    complete_raw = False
    try:
        if archive.exists() or (dest / "completed-job").exists():
            raise FileExistsError(archive)
        start = time.monotonic()
        if redirect:
            with raw.open("xb") as out:
                subprocess.run(timed, cwd=work, stdout=out, check=True)
        else:
            subprocess.run(timed, cwd=work, check=True)
        seconds = time.monotonic() - start
        size = raw.stat().st_size
        if not size:
            raise RuntimeError(f"Empty alignment file: {raw}")
        complete_raw = True
        rss = next(int(line.split(":")[-1]) for line in perf.read_text().splitlines()
                   if "Maximum resident set size" in line)
        summary = f"alignment_seconds={seconds:.3f}\npeak_rss_KiB={rss}\nraw_bytes={size}\n"
        with perf.open("a") as out:
            out.write(summary)
        print(summary, flush=True)
        subprocess.run(["zstd", "-q", "-1", f"-T{spec.cores}", raw, "-o", partial], check=True)
        subprocess.run(["zstd", "-q", "-t", partial], check=True)
        partial.rename(archive)
        label = "bowtie" if spec.tool == "bowtie2" else spec.index_tool
        (dest / ("time_" + label)).write_text(f"{seconds / 60:.6f}\n")
        (dest / "completed-job").write_text(job + "\n")
        print(f"Verified {archive}", flush=True)
    finally:
        partial.unlink(missing_ok=True)
        if not complete_raw or (dest / "completed-job").exists():
            shutil.rmtree(work)
        else:
            print(f"Archive failed. Raw alignment is on {socket.gethostname()} at {raw}", flush=True)


def submit(spec, slurm_placement):
    dest = spec.result_dir()
    if (dest / "completed-job").is_file():
        print("Already complete:", dest)
        return
    idx = index_dir(spec.index_tool, spec.dataset)
    dependency = []
    if not (idx / "completed-job").is_file():
        receipt = idx / "submitted-job"
        job = receipt.read_text().strip() if receipt.is_file() else ""
        if not job.isdecimal():
            raise RuntimeError(f"No completed or submitted index for {spec.index_tool} / {spec.dataset} in {idx}")
        dependency = ["--dependency=afterok:" + job]
    dest.mkdir(parents=True, exist_ok=True)
    log = str(dest / "slurm-%j.out")
    step = ["srun", "-n1", "-c", str(spec.cores), "--cpu-bind=cores", "/usr/bin/python3", "-Bu", str(SCRIPT),
            "run", spec.tool, "--dataset", spec.dataset, "--query", spec.query, "--cores", str(spec.cores)]
    if spec.pi is not None:
        step += ["--pi", str(spec.pi)]
    job = submit_once(dest / "submitted-job", [
        "-p", "cpu", "-N1", "-n1", "-c", str(spec.cores), *slurm_placement, *dependency,
        "--mem=" + ALIGN_MEMORY[spec.tool], "--time=" + ALIGN_TIME_LIMIT, "--job-name=fig4_" + spec.tool,
        "--chdir=" + str(dest), "--output=" + log, "--error=" + log, "--wrap=exec " + shlex.join(step)])
    print(spec.tool, job, dest, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    for mode in ("commands", "submit"):
        sub = modes.add_parser(mode, help="preview tool commands" if mode == "commands" else "submit Slurm jobs")
        add_selection(sub, "datasets", READ_LIMITS, ALIGN_DATASETS)
        add_selection(sub, "queries", QUERY_SETS, ALIGN_QUERIES)
        add_selection(sub, "tools", ALIGN_MEMORY, ALIGN_TOOLS)
        sub.add_argument("--pi", type=identity, nargs="+", default=PERCENT_IDENTITIES,
                         help="percentage identities for BLAST and PARMIK")
        sub.add_argument("--cores", type=positive_int, default=ALIGN_CORES, help="physical cores per alignment job")
    worker = modes.add_parser("run", help="worker invoked by Slurm")
    worker.add_argument("tool", choices=ALIGN_MEMORY)
    # Old queued jobs invoke 'run TOOL' with the pilot arguments implicit.
    worker.add_argument("--dataset", choices=READ_LIMITS, default="SRR12432009")
    worker.add_argument("--query", choices=QUERY_SETS, default="NC_045512")
    worker.add_argument("--cores", type=positive_int, default=8)
    worker.add_argument("--pi", type=identity, default=90)
    args = parser.parse_args()

    if args.mode == "run":
        pi = None if args.tool in ("bowtie2", "minimap2") else args.pi
        run(Alignment(args.tool, args.dataset, args.query, args.cores, pi))
        return
    try:
        datasets = selection(args.datasets, READ_LIMITS)
        queries = selection(args.queries, QUERY_SETS)
        tools = selection(args.tools, ALIGN_MEMORY)
        identities = list(dict.fromkeys(identity(pi) for pi in args.pi))
        cores = positive_int(args.cores)
        if not identities:
            raise ValueError("Select at least one percentage identity")
    except (ValueError, argparse.ArgumentTypeError) as error:
        parser.error(str(error))
    slurm_placement = placement() if args.mode == "submit" else []
    for dataset, query, tool in product(datasets, queries, tools):
        thresholds = [None] if tool in ("bowtie2", "minimap2") else identities
        for pi in thresholds:
            spec = Alignment(tool, dataset, query, cores, pi)
            if args.mode == "submit":
                submit(spec, slurm_placement)
            else:
                cmd, raw, redirect = alignment(spec, Path("/tmp/WORK"))
                print(tool, shlex.join(cmd) + (" > " + str(raw) if redirect else ""))


if __name__ == "__main__":
    main()

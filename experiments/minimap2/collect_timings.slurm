#!/usr/bin/python3
#SBATCH --job-name=mm2_times
#SBATCH --partition=nolim
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=256M
#SBATCH --time=00:10:00
#SBATCH --chdir=/u/rgq5aw/GIT/PARMIK/experiments/minimap2
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

"""Collect the final Slurm allocation times for an index and its two queries."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import NamedTemporaryFile
import time


def final_records(job_ids):
    terminal = {"BOOT_FAIL", "CANCELLED", "COMPLETED", "DEADLINE", "FAILED", "NODE_FAIL",
                "OUT_OF_MEMORY", "PREEMPTED", "REVOKED", "SPECIAL_EXIT", "TIMEOUT"}
    command = ["sacct", "-X", "-n", "-P", "-j", ",".join(job_ids),
               "-o", "JobIDRaw,JobName%80,State%40,ExitCode,ElapsedRaw,NodeList"]
    # Dependencies can clear before the accounting database receives the final update.
    for attempt in range(30):
        result = subprocess.run(command, capture_output=True, text=True)
        records = {}
        if result.returncode == 0:
            for line in result.stdout.splitlines():
                job, name, state, code, seconds, node = line.split("|")
                state = state.split()[0] if state else ""
                if state in terminal and (state != "COMPLETED" or (code and seconds.isdigit())):
                    records[job] = (name, state, code, seconds, node)
            if all(job in records for job in job_ids):
                return records
        if attempt < 29:
            time.sleep(5)
    raise SystemExit(f"Missing final sacct records for {', '.join(job_ids)}. {result.stderr.strip()}")


def index_status(dataset, name, job, index):
    log = Path(dataset) / "index" / f"{name}-{job}.out"
    # Older builds have archived logs named Index.out. Only an actual index
    # build writes a memory report with its job ID; cache hits skip that step.
    if not log.is_file() and (index.parent / f"maxrss-{job}.txt").is_file():
        log = log.with_name("Index.out")
    lines = log.read_text().splitlines()
    if f"Index saved to {index}" in lines:
        return "measured"
    if f"Using existing index {index}" in lines:
        return "reused"
    raise SystemExit(f"Could not establish whether {job} built the index from {log}")


def write_minutes(path, seconds, job):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as tmp:
        tmp.write(f"{int(seconds) / 60:.6f}\n")
    os.replace(tmp.name, path)
    print(f"Slurm job {job}: {seconds} seconds -> {path}")


def main(dataset, index_job, nc_job, sars_job):
    project = Path(os.environ.get("PARMIK_PROJECT", "/p/lava/parmik/partialMatcherProject"))
    index_dir = project / "tools" / "minimap2" / dataset / "index"
    index = index_dir / f"{dataset}_reads_k11_w5.mmi"
    figure_dir = project / "tools" / "parmik" / "IK_SSW_PF" / dataset
    jobs = [index_job, nc_job, sars_job]
    records = final_records(jobs)
    for job, query in zip(jobs, ["", "NC_045512", "SarsGenome"]):
        name, state, code, seconds, node = records[job]
        print(f"{name} (Slurm job {job}, node {node}): {state}, exit {code}")
        if state != "COMPLETED" or code != "0:0":
            continue
        if not query:
            if index_status(dataset, name, job, index) == "measured":
                write_minutes(index_dir / "time_minimap2_index", seconds, job)
            else:
                print(f"Job {job} reused {index}")
            continue
        if int(seconds) == 0:
            print(f"Skipping job {job}: Slurm reported zero elapsed seconds for the alignment")
            continue

        # All three PI cutoffs use the same minimap2 alignment.
        for pi in (85, 90, 95):
            folder = figure_dir / query / f"IKT0_K11_PI{pi}_M4_T1_SC1_P_2484_1111_2444_2288_2848"
            write_minutes(folder / "time_minimap2", seconds, job)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit("Usage: collect_timings.slurm DATASET INDEX_JOB NC_045512_JOB SarsGenome_JOB")
    main(*sys.argv[1:])

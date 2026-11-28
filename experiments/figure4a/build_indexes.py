#!/usr/bin/env python3
"""Preview or submit index builds once per read dataset for Figure 4(a)."""
import argparse
import mmap
import os
import shlex
import struct
import subprocess
import tempfile
import time
from pathlib import Path

from figure4a_config import (
    BLAST_BIN, BOWTIE_BIN, MINIMAP_BIN, INDEX_CORES, INDEX_DATASETS, INDEX_MEMORY, INDEX_TIME_LIMIT, INDEX_TOOLS,
    PENALTIES, READ_LIMITS, REPO, add_selection, bind_cores, index_dir, placement,
    positive_int, query_path, reads_path, selection, submit_once,
)

RANGES = REPO / "experiments/parmik/IK_SSW_PF/SRR12432009/index/kmerRanges/kmerRanges"
SCRIPT = Path(__file__).resolve()
# The original pending accounting job calls 'collect' without any arguments.
LEGACY_DATASETS = ("SRR14381418", "SRR14381421", "SRR14381422")
LEGACY_TOOLS = ("bowtie2", "parmik", "minimap2", "blast")


def builder_cores(tool, requested):
    return requested if tool in ("bowtie2", "minimap2") else 1


def build_command(tool, dataset, work, cores):
    reads = reads_path(dataset)
    if tool == "blast":
        cmd = [BLAST_BIN / "makeblastdb", "-in", reads, "-dbtype", "nucl",
               "-out", work / "blastIndex"]
        products = ["blastIndex." + ext for ext in ("ndb", "nhr", "nin", "not", "nsq", "ntf", "nto")]
    elif tool == "bowtie2":
        cmd = [BOWTIE_BIN / "bowtie2-build", "--threads", str(cores), reads, work / dataset]
        products = [f"{dataset}.{part}.bt2" for part in ("1", "2", "3", "4", "rev.1", "rev.2")]
    elif tool == "minimap2":
        products = [dataset + "_reads_k11_w5.mmi"]
        cmd = [MINIMAP_BIN, "-t", str(cores), "-k", "11", "-w", "5",
               "-d", work / products[0], reads]
    else:
        limit = READ_LIMITS[dataset]
        products = [f"ck_T0_K11_r{limit}"]
        cmd = [REPO / "src/parmik", "-a", "0", "-s", "50", "-c", "150", "-t", "0", "-k", "11", "-w", "1",
               "-i", str(limit), "-j", "30000", "-r", reads, "-q", query_path("NC_045512"), "-p", PENALTIES, "-o", work,
               "-f", str(work) + "/", "-n", RANGES]
    return list(map(str, cmd)), products


def run(tool, dataset, cores):
    dest = index_dir(tool, dataset)
    job = os.environ["SLURM_JOB_ID"]
    if (dest / "completed-job").exists():
        raise FileExistsError(dest / "completed-job")
    bind_cores(cores)
    with tempfile.TemporaryDirectory(prefix=f".work-{job}-", dir=dest) as tmp:
        work = Path(tmp)
        cmd, products = build_command(tool, dataset, work, cores)
        print(shlex.join(cmd), flush=True)
        perf = dest / f"performance-{job}.txt"
        start = time.monotonic()
        subprocess.run(["/usr/bin/time", "-v", "-o", perf, *cmd], cwd=work, check=True)
        elapsed = time.monotonic() - start
        for name in products:
            if not (work / name).is_file() or not (work / name).stat().st_size:
                raise RuntimeError(f"Missing or empty index component: {name}")
        if tool == "blast":
            subprocess.run([BLAST_BIN / "blastdbcmd", "-db", work / "blastIndex",
                            "-info"], check=True)
        if tool == "parmik":
            name = products[0]
            historical = dest.parent / name
            if historical.is_file() and (work / name).stat().st_size != historical.stat().st_size:
                # Each K=11 entry stores a uint32 key, a uint64 count, and uint32 read IDs.
                with (work / name).open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as index:
                    buckets, = struct.unpack_from("<Q", index)
                    offset = 8
                    for _ in range(buckets):
                        _, count = struct.unpack_from("<IQ", index, offset)
                        offset += 12 + 4 * count
                    if not buckets or offset != len(index):
                        raise RuntimeError(f"Incomplete PARMIK index: {name}")
        for item in work.iterdir():
            item.replace(dest / item.name)
        (dest / "completed-job").write_text(job + "\n")
        print(f"Index built in {elapsed:.3f} seconds. Resource usage is recorded in {perf.name}.", flush=True)


def collect(datasets, tools):
    fields = "JobIDRaw,State,ExitCode,ElapsedRaw,NodeList,AllocCPUS,ReqMem,MaxRSS,TotalCPU"
    failures = []
    for dataset in datasets:
        for tool in tools:
            dest = index_dir(tool, dataset)
            marker = dest / "completed-job"
            label = "bowtie" if tool == "bowtie2" else tool
            timing = dest / f"time_{label}_index"
            receipt = dest / "submitted-job"
            job = (receipt if receipt.exists() else marker).read_text().strip()
            if marker.is_file() and timing.is_file() and (dest / f"slurm-{job}.tsv").is_file():
                continue
            data = ""
            for attempt in range(12):
                data = subprocess.check_output(["sacct", "-P", "-j", job, "-o", fields], text=True)
                row = next((line.split("|") for line in data.splitlines() if line.startswith(job + "|")), [])
                if row and row[1] not in {"RUNNING", "COMPLETING", "PENDING"} and row[3].isdigit():
                    break
                time.sleep(5)
            (dest / f"slurm-{job}.tsv").write_text(data.replace("|", "\t"))
            if not row or row[1:3] != ["COMPLETED", "0:0"] or not marker.is_file() or marker.read_text().strip() != job:
                failures.append(job)
                continue
            timing.write_text(f"{int(row[3]) / 60:.6f}\n")
    if failures:
        raise RuntimeError("Index jobs without verified completion: " + ", ".join(failures))


def submit(datasets, tools, requested_cores):
    slurm_placement = placement()
    outstanding = []
    jobs = []
    needs_accounting = False
    for dataset in datasets:
        for tool in tools:
            dest = index_dir(tool, dataset)
            dest.mkdir(parents=True, exist_ok=True)
            marker = dest / "completed-job"
            if marker.is_file():
                job = marker.read_text().strip()
                print("Already built:", dest)
                label = "bowtie" if tool == "bowtie2" else tool
                if not (dest / f"time_{label}_index").is_file() or not (dest / f"slurm-{job}.tsv").is_file():
                    needs_accounting = True
            else:
                receipt = dest / "submitted-job"
                if not receipt.exists() and any(dest.iterdir()):
                    raise FileExistsError(f"Unmanaged index directory: {dest}")
                cores = str(builder_cores(tool, requested_cores))
                step = ["srun", "-n1", "-c", cores, "--cpu-bind=cores", "/usr/bin/python3", "-B", str(SCRIPT),
                        "run", tool, dataset, "--cores", cores]
                log = str(dest / "slurm-%j.out")
                job = submit_once(receipt, [
                    "-p", "cpu", "-N1", "-n1", "-c", cores, *slurm_placement, "--mem=" + INDEX_MEMORY[tool],
                    "--time=" + INDEX_TIME_LIMIT, "--job-name=idx_" + tool + "_" + dataset, "--chdir=" + str(dest),
                    "--output=" + log, "--error=" + log, "--wrap=exec " + shlex.join(step)])
                print(dataset, tool, job, dest, flush=True)
                outstanding.append(job)
                needs_accounting = True
            jobs.append(job)

    if not needs_accounting:
        return
    # Reuse the original collector receipt when resubmitting its exact selection.
    if set(datasets) == set(LEGACY_DATASETS) and set(tools) == set(LEGACY_TOOLS):
        dest = index_dir("bowtie2", LEGACY_DATASETS[0])
        receipt = dest / "index-accounting-job"
    else:
        dest = index_dir(tools[0], datasets[0])
        receipt = dest / ("index-accounting-" + "-".join(sorted(jobs)) + "-job")
    log = str(dest / "index-accounting-%j.out")
    dependency = ["--dependency=afterany:" + ":".join(outstanding)] if outstanding else []
    step = ["/usr/bin/python3", "-B", str(SCRIPT), "collect", "--datasets", *datasets, "--tools", *tools]
    job = submit_once(receipt, [
        "-p", "cpu", "-N1", "-n1", "-c1", "--mem=256M", "--time=00:20:00", "--job-name=index_accounting",
        *dependency, "--chdir=" + str(dest), "--output=" + log, "--error=" + log, "--wrap=exec " + shlex.join(step)])
    print("Final Slurm timing collection", job, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    for mode in ("commands", "submit", "collect"):
        sub = modes.add_parser(mode)
        # Previously submitted 'collect' jobs used the original fixed set of 12.
        default_datasets = list(LEGACY_DATASETS) if mode == "collect" else INDEX_DATASETS
        default_tools = list(LEGACY_TOOLS) if mode == "collect" else INDEX_TOOLS
        add_selection(sub, "datasets", READ_LIMITS, default_datasets)
        add_selection(sub, "tools", INDEX_MEMORY, default_tools)
        if mode != "collect":
            sub.add_argument("--cores", type=positive_int, default=INDEX_CORES,
                             help="cores for Bowtie 2 and minimap2 builds (BLAST and PARMIK use one)")
    worker = modes.add_parser("run", help="worker invoked by Slurm")
    worker.add_argument("tool", choices=INDEX_MEMORY)
    worker.add_argument("dataset", choices=READ_LIMITS)
    worker.add_argument("--cores", type=positive_int, default=1)
    args = parser.parse_args()
    if args.mode == "run":
        run(args.tool, args.dataset, builder_cores(args.tool, args.cores))
        return
    try:
        datasets = selection(args.datasets, READ_LIMITS)
        tools = selection(args.tools, INDEX_MEMORY)
        if args.mode != "collect":
            cores = positive_int(args.cores)
    except (ValueError, argparse.ArgumentTypeError) as error:
        parser.error(str(error))
    if args.mode == "collect":
        collect(datasets, tools)
    elif args.mode == "submit":
        submit(datasets, tools, cores)
    else:
        for dataset in datasets:
            for tool in tools:
                work = index_dir(tool, dataset) / ".work-JOB"
                cmd, _ = build_command(tool, dataset, work, builder_cores(tool, cores))
                print(shlex.join(cmd))


if __name__ == "__main__":
    main()

"""Shared settings for Figure 4(a). Lists can also be overridden on the command line."""
import argparse
import fcntl
import os
import socket
import subprocess
from pathlib import Path


# Available Figure 4(a) data. Values are PARMIK's historical read limits.
READ_LIMITS = {
    "SRR12432009": 17_000_000,
    "SRR14381418": 17_000_000,
    "SRR14381421": 25_000_000,
    "SRR14381422": 20_000_000,
}

# Alignment settings for run_alignments.py. Use ["all"] for every dataset or query set.
QUERY_SETS = ["NC_045512", "SarsGenome"]
ALIGN_DATASETS = ["SRR12432009"]
ALIGN_QUERIES = ["NC_045512"]
ALIGN_CORES = 8
PERCENT_IDENTITIES = [90]  # All three panels: [85, 90, 95]
ALIGN_TOOLS = ["bowtie2", "blast", "parmik-m4", "parmik-m7", "minimap2"]
ALIGN_MEMORY = {"bowtie2": "96G", "blast": "400G", "parmik-m4": "160G", "parmik-m7": "160G", "minimap2": "32G"}
ALIGN_TIME_LIMIT = "2-00:00:00"

# Index settings for build_indexes.py. Each index can serve both query sets.
INDEX_DATASETS = ["SRR14381418", "SRR14381421", "SRR14381422"]
INDEX_CORES = 1  # Bowtie 2 and minimap2 builders can use more.
INDEX_TOOLS = ["bowtie2", "parmik", "minimap2", "blast"]
INDEX_MEMORY = {"bowtie2": "48G", "parmik": "400G", "minimap2": "48G", "blast": "48G"}
INDEX_TIME_LIMIT = "1-00:00:00"

# Both stages use the pilot's CPU model, tool versions, and index locations.
NODES = {"bigcat02", "bigcat03", "bigcat04", "bigcat05", "bigcat06"}
CPU_MODEL = "Xeon(R) Gold 6130 "
CONSTRAINT = "skylake"

REPO = Path(__file__).resolve().parents[2]
BASE = Path("/p/lava/parmik")
PROJECT = BASE / "partialMatcherProject"
TOOLS = PROJECT / "tools"
PENALTIES = REPO / "experiments/parmik/CK_SSW_ID_PRCNTG/PenaltySets/2484_1111_2444_2288_2848"
BUILDS = {"bowtie2": "2.5.5", "blast": "2.17.0+", "minimap2": "2.31-r1302", "parmik": "e0ae366"}
BLAST_BIN = BASE / "blast" / ("ncbi-blast-" + BUILDS["blast"]) / "bin"
BOWTIE_BIN = BASE / "bowtie2" / ("bowtie2-" + BUILDS["bowtie2"] + "-linux-x86_64")
MINIMAP_BIN = BASE / "minimap2" / ("minimap2-" + BUILDS["minimap2"].split("-r")[0] + "_x64-linux") / "minimap2"


def reads_path(dataset):
    return PROJECT / "datasets/metagenomicDB" / dataset / (dataset + "_reads")


def query_path(query):
    return PROJECT / "datasets/queryFiles/covidQueryFiles" / (query + "_queries")


def index_dir(tool, dataset):
    if tool == "parmik":
        name = "figure4a-" + BUILDS[tool]
        if dataset == "SRR12432009" and BUILDS[tool] == "e0ae366":
            name = "pilot-e0ae366-20261122"
        return TOOLS / "parmik/CK_INDEX" / dataset / name
    return TOOLS / tool / dataset / "index" / BUILDS[tool]


def selection(values, available):
    if values == ["all"]:
        return list(available)
    if not values or any(value not in available for value in values):
        raise ValueError(f"Select from {', '.join(available)} or use 'all' alone")
    return list(dict.fromkeys(values))


def positive_int(text):
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return value


def add_selection(parser, name, available, default):
    parser.add_argument("--" + name, nargs="+", choices=[*available, "all"], default=default,
                        help=f"select one or more, or 'all' (default: {' '.join(default)})")


def placement():
    hosts = set(subprocess.check_output(["sinfo", "-Nhp", "cpu", "-o", "%N"], text=True).split())
    if not hosts.intersection(NODES):
        raise RuntimeError(f"No configured {CPU_MODEL.strip()} nodes in the CPU partition")
    args = ["--hint=nomultithread", "--constraint=" + CONSTRAINT]
    excluded = sorted(hosts - NODES)
    if excluded:
        args.append("--exclude=" + ",".join(excluded))
    return args


def bind_cores(count):
    model = next(line.partition(":")[2].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                 if line.startswith("model name"))
    physical = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        key = tuple((topology / name).read_text().strip() for name in ("physical_package_id", "core_id"))
        physical.setdefault(key, cpu)
    if CPU_MODEL not in model or len(physical) != count or int(os.environ["SLURM_CPUS_PER_TASK"]) != count:
        raise RuntimeError(f"Unexpected CPU placement: {model}, allowed physical cores {physical}, requested {count}")
    os.sched_setaffinity(0, physical.values())
    os.environ.update(LC_ALL="C", OMP_NUM_THREADS=str(count))
    print(f"Host {socket.gethostname()} | {model} | {count} physical cores | logical CPUs {list(physical.values())}",
          flush=True)


def submit_once(receipt, arguments):
    """Record the Slurm job ID once, including simultaneous submissions of the same run."""
    with receipt.open("a+") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        handle.seek(0)
        job = handle.read().strip()
        if not job:
            response = subprocess.check_output(["sbatch", "--parsable", *arguments], text=True)
            job = response.strip().split(";")[0]
            if not job.isdecimal():
                raise RuntimeError(f"Check the Slurm queue before retrying: {response}")
            handle.write(job + "\n")
        return job

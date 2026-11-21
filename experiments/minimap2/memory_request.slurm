#!/usr/bin/python3
#SBATCH --job-name=mm2_memory
#SBATCH --partition=cpu,nolim
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=256M
#SBATCH --time=00:05:00
#SBATCH --chdir=/u/rgq5aw/GIT/PARMIK/experiments/minimap2
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

"""Print a RAM request in GiB, optionally applying it to dependent, pending jobs."""
from pathlib import Path
import re
import subprocess
import sys


def memory_request(directory, ceiling):
    peak_kib = 0
    for report in directory.glob("maxrss-*.txt"):
        # GNU time adds an exit-status/signal message for unsuccessful commands.
        match = re.fullmatch(r"minimap2_peak_rss_KiB=(\d+)\n?", report.read_text())
        if match:
            peak_kib = max(peak_kib, int(match[1]))
    if not peak_kib:
        return ceiling
    # Allow 2x the pilot peak for variation across inputs. Round up to 4 GiB.
    block = 4 * 1024**2
    return min(ceiling, max(8, 4 * ((2 * peak_kib + block - 1) // block)))


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    limit = memory_request(directory, int(sys.argv[2]))
    print(f"{limit}G", flush=True)
    for job in sys.argv[3:]:
        subprocess.run(["scontrol", "update", f"JobId={int(job)}", f"MinMemoryNode={limit * 1024}"], check=True)

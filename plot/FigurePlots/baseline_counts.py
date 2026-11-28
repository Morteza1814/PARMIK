"""Read the comparator's direct, baseline-only TP and FN counts at each R."""
from pathlib import Path


def read_baseline_counts(path):
    counts = {}
    previous = None
    for number, line in enumerate(Path(path).read_text().splitlines(), 1):
        fields = line.split()
        if not fields:
            continue
        if len(fields) != 3 or not all(f.isascii() and f.isdigit() for f in fields):
            raise ValueError(f"{path}:{number}: expected nonnegative integers R, TP, FN")
        r, tp, fn = map(int, fields)
        if not 1 <= r <= 2**63 - 1 or (previous is not None and r != previous + 1):
            raise ValueError(f"{path}:{number}: thresholds must be positive and contiguous")
        if previous is not None and tp + fn > sum(counts[previous]):
            raise ValueError(f"{path}:{number}: eligible baseline counts increase with R")
        counts[r] = tp, fn
        previous = r
    if not counts:
        raise ValueError(f"{path}: empty baseline recall report")
    return counts

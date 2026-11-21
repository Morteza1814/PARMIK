#!/bin/bash
# One argument builds the read index. A second argument selects the query set to align.
set -euo pipefail

dataset=${1:?expected a read dataset}
project=${PARMIK_PROJECT:-/p/lava/parmik/partialMatcherProject}
minimap2=${MINIMAP2_BIN:-/p/lava/parmik/minimap2/minimap2-2.26_x64-linux/minimap2}
dataset_dir="$project/tools/minimap2/$dataset"
index="$dataset_dir/index/${dataset}_reads_k11_w5.mmi"

run_measured() {
    local report="$1/maxrss-${SLURM_JOB_ID:-manual-$$}.txt"
    shift
    srun --ntasks=1 --cpus-per-task=1 --cpu-bind=threads \
        /usr/bin/time -f 'minimap2_peak_rss_KiB=%M' -o "$report" "$minimap2" "$@"
}

version=$("$minimap2" --version)
if [[ $version != 2.26-r1175 ]]; then
    echo "Expected minimap2 2.26-r1175, found $version at $minimap2" >&2
    exit 1
fi
printf 'Minimap2 %s on %s\n' "$version" "$(hostname)"
LC_ALL=C lscpu | awk '/^Model name:/'

if [[ $# -eq 1 ]]; then
    if [[ -s "$index" ]]; then
        echo "Using existing index $index"
        exit 0
    fi
    reads="$project/datasets/metagenomicDB/$dataset/${dataset}_reads"
    mkdir -p "$dataset_dir/index"
    tmp=$(mktemp "$index.XXXXXX")
    trap 'rm -f -- "$tmp"' EXIT
    run_measured "$dataset_dir/index" -t 1 -k 11 -w 5 -d "$tmp" "$reads"
    mv -- "$tmp" "$index"
    echo "Index saved to $index"
    exit 0
fi

query=$2
queries="$project/datasets/queryFiles/covidQueryFiles/${query}_queries"
if [[ ! -s "$index" ]]; then
    echo "Missing index $index. Submit experiments/minimap2/$dataset/index/Index.slurm first." >&2
    exit 1
fi
mkdir -p "$dataset_dir/$query"
sam="$dataset_dir/$query/newm15.sam"
tmp=$(mktemp "$sam.XXXXXX")
trap 'rm -f -- "$tmp"' EXIT
run_measured "$dataset_dir/$query" \
    -t 1 -a -k 11 -w 5 -N 200000 -p 0.1 -U 0 -f 0.0002 \
    --frag=yes -A 2 -B 8 -O 12,32 -E 2,1 -r 100 -n 2 -m 15 -s 40 -g 100 \
    -2 -K 50m --heap-sort=yes --secondary=yes "$index" "$queries" > "$tmp"
mv -- "$tmp" "$sam"
echo "SAM saved to $sam"

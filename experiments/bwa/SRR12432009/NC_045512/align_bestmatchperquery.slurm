#!/usr/bin/env bash
#SBATCH --job-name=bwa_bestmatch
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=bwa-bestmatch-%j.out
set -euo pipefail

if [[ $# != 4 ]]; then
    echo "Usage: sbatch $0 BWA INDEX_PREFIX QUERY_FASTA OUTPUT_DIR" >&2
    exit 2
fi
bwa=$1
index=$2
queries=$3
dest=$4
mkdir -p -- "$dest"
archive=$dest/bwa-k11.sam.zst
if [[ -e $archive ]]; then
    echo "Output already exists: $archive" >&2
    exit 1
fi

work=$(mktemp -d -- "$dest/.bwa-k11.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
"$bwa" mem -t "${SLURM_CPUS_PER_TASK:-8}" -k 11 "$index" "$queries" > "$work/bwa-k11.sam"
zstd -q -T2 -3 "$work/bwa-k11.sam" -o "$work/bwa-k11.sam.zst"
zstd -qt "$work/bwa-k11.sam.zst"
ln -- "$work/bwa-k11.sam.zst" "$archive"

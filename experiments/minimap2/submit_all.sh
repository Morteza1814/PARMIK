#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

# Use measured peaks from the largest read file when they are available.
pilot="${PARMIK_PROJECT:-/p/lava/parmik/partialMatcherProject}/tools/minimap2/SRR14381421"
index_memory=$(python3 memory_request.slurm "$pilot/index" 120)
alignment_memory=$(python3 memory_request.slurm "$pilot/NC_045512" 80)

for dataset in SRR12432009 SRR14381418 SRR14381421 SRR14381422; do
    index_job=$(sbatch --parsable --mem="$index_memory" "$dataset/index/Index.slurm")
    printf '%s index job %s\n' "$dataset" "$index_job"
    job_ids=("${index_job%%;*}")
    for query in NC_045512 SarsGenome; do
        job=$(sbatch --parsable --mem="$alignment_memory" --dependency="afterok:${index_job%%;*}" --kill-on-invalid-dep=yes \
            "$dataset/$query/${dataset}_${query}.slurm")
        job_ids+=("${job%%;*}")
        printf '%s/%s alignment job %s\n' "$dataset" "$query" "$job"
    done
    dependency=$(IFS=:; echo "${job_ids[*]}")
    timing_job=$(sbatch --parsable --dependency="afterany:$dependency,singleton" --job-name="mm2_times_$dataset" \
        collect_timings.slurm "$dataset" "${job_ids[@]}")
    printf '%s timing collection job %s\n' "$dataset" "$timing_job"
done

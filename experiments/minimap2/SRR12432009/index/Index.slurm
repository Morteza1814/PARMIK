#!/bin/bash
#SBATCH --job-name=mm2_index_SRR12432009
#SBATCH --partition=cpu
#SBATCH --constraint=skylake
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=120G
#SBATCH --time=4-00:00:00
#SBATCH --chdir=/u/rgq5aw/GIT/PARMIK/experiments/minimap2/SRR12432009/index
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

exec bash ../../run_minimap2.sh "${1:-SRR12432009}"

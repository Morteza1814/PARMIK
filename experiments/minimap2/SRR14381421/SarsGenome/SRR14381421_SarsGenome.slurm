#!/bin/bash
#SBATCH --job-name=mm2_SRR14381421_SarsGenome
#SBATCH --partition=cpu
#SBATCH --constraint=skylake
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=4-00:00:00
#SBATCH --chdir=/u/rgq5aw/GIT/PARMIK/experiments/minimap2/SRR14381421/SarsGenome
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

exec bash ../../run_minimap2.sh SRR14381421 SarsGenome

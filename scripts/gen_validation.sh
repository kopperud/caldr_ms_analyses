#!/bin/bash

## Generate one SLURM script per (setup, dataset) for the scripts/validation_*.R analyses.
## Run from the project root:  bash scripts/gen_validation.sh
## Then submit with:           for f in slurm_scripts/mcmc_validation_*.sh; do sbatch "$f"; done

setups=(zero one two three)
n_datasets=20

mkdir -p slurm_scripts logs output

for setup in "${setups[@]}"; do
  for i in $(seq 1 ${n_datasets}); do
    file_basename="mcmc_validation_${setup}_${i}"

    content="#!/usr/bin/env sh
#SBATCH --job-name=validation_${setup}_${i}
#SBATCH --time=1-20:45:00
#SBATCH --mail-type=END
#SBATCH --mail-user=bjorn.kopperud@biol.lu.se
#SBATCH --mem=16GB
#SBATCH --output=logs/${file_basename}.log
#SBATCH --error=logs/${file_basename}.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=12
#SBATCH --partition=lu48

module load GCC/14.3.0
module load R/4.5.2

Rscript scripts/validation_${setup}.R ${i}
"

    echo "$content" > "slurm_scripts/${file_basename}.sh"
  done
done

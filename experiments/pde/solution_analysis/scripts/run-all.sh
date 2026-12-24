#!/bin/bash
#SBATCH --job-name=heat-solutions
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH --output=heat-solutions-%j.out
#SBATCH --error=heat-solutions-%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

mkdir -p results_heatlin_solution results_heatnonlin_solution

# Linear implicit Euler: only the two commands supplied by the author.
srun -n 4 --time=00:05:00 ./src/heatlin-original_solution -ntime 500 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -mc 64 > results/heatlin_original.dat
srun -n 4 --time=00:05:00 ./src/heatlin-original_solution -ntime 500 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -mc 64 > results/heatlin_original.dat
srun -n 4 --time=00:05:00 ./src/heatlin-hermite_harmonic_solution -eps0 1e-5 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -mc 64 > results/heatlin_hermite_harmonic.dat

# Linear SDIRK2.
srun -n 4 --time=00:05:00 ./src/heatlin-article_SDIRK_solution -ntime 500 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -mc 64 > results/heatlin_article_SDIRK.dat
srun -n 4 --time=00:05:00 ./src/heatlin-original_SDIRK_solution -ntime 500 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -mc 64 > results/heatlin_original_SDIRK.dat
srun -n 4 --time=00:05:00 ./src/heatlin-hermite_harmonic_SDIRK_solution -eps0 1e-5 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -mc 64 > results/heatlin_hermite_harmonic_SDIRK.dat

# Nonlinear implicit Euler with Richardson estimation.
srun -n 4 --time=00:05:00 ./src/heatnonlin-article_solution -ntime 3500 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -sc 0 -cf 2 -mc 256 > results/heatnonlin_article.dat
srun -n 4 --time=00:05:00 ./src/heatnonlin-original_solution -ntime 3500 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -sc 0 -cf 2 -mc 256 > results/heatnonlin_original.dat
srun -n 4 --time=00:05:00 ./src/heatnonlin-hermite_harmonic_solution -eps0 1e-5 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -sc 0 -cf 2 -mc 256 > results/heatnonlin_hermite_harmonic.dat

# Nonlinear SDIRK2.
srun -n 4 --time=00:05:00 ./src/heatnonlin-article_SDIRK_solution -ntime 3500 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -sc 0 -cf 2 -mc 256 > results/heatnonlin_article_SDIRK.dat
srun -n 4 --time=00:05:00 ./src/heatnonlin-original_SDIRK_solution -ntime 3500 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -sc 0 -cf 2 -mc 256 > results/heatnonlin_original_SDIRK.dat
srun -n 4 --time=00:05:00 ./src/heatnonlin-hermite_harmonic_SDIRK_solution -eps0 1e-5 -eps 1e-9 -nx 1025 -tol 1e-9 -mi 20 -sc 0 -cf 2 -mc 256 > results/heatnonlin_hermite_harmonic_SDIRK.dat

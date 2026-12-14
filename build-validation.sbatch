#!/bin/bash -l
#SBATCH --job-name=tilted-build
#SBATCH --partition=p.sakura
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=96G
#SBATCH --time=00:45:00
#SBATCH --output=cold-build-%j.log
set -eo pipefail
source ./env-sakura.sh
cmake -S . -B build -DCMAKE_CXX_COMPILER=mpig++ -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel "$SLURM_CPUS_PER_TASK"
srun --ntasks=1 ctest --test-dir build --output-on-failure

#!/bin/bash -l
#SBATCH --partition=p.sakura
#SBATCH --job-name=tilt-N11-compare
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:12:00
#SBATCH --output=tilted-compare-%j.log
set -eo pipefail
root=/sakura/ptmp/yche/test_tilted
source "$root/env-sakura.sh"
set -u
cd "$1"
ref=/sakura/ptmp/yche/test4_vs_yogao_N11_20261123
srun -n8 --cpu-bind=cores "$root/bin/scf_tilted_bhns" data.id --sample "$ref/input/points.txt" fields.csv > sample.log
srun -n1 --cpu-bind=cores "$root/bin/infinity" data.id/fields.dat > infinity.log
srun -n1 --cpu-bind=cores "$root/bin/rays" data.id/fields.dat > rays.log

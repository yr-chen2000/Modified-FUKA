#!/bin/bash -l
#SBATCH --partition=p.sakura
#SBATCH --job-name=tilt-ref-reader
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:07:00
#SBATCH --output=resolution-reader-%j.log
set -eo pipefail
root=/sakura/ptmp/yche/test_tilted
ref=/sakura/ptmp/yche/test4_vs_yogao_N11_20261123
source "$ref/cluster-env.sh"
set -u
cd "$root/validation/rotation-20261127"
mkdir resolution-check
cd resolution-check
for n in 11 15; do
    src="$root/examples/mass-N${n}.tar.gz"
    sha256sum "$src" >> archive.sha256
    tar xzf "$src" "mass-N${n}.id"
    mkdir "N$n"
    srun -n8 --cpu-bind=cores "$ref/bin/yogao/scf_tilted_bhns" "mass-N${n}.id" --sample "$ref/input/points.txt" "N$n/fields.csv" > "N$n/sample.log"
    srun -n1 --cpu-bind=cores "$ref/bin/yogao/infinity" "mass-N${n}.id/fields.dat" > "N$n/infinity.log"
    srun -n1 --cpu-bind=cores "$ref/bin/yogao/rays" "mass-N${n}.id/fields.dat" > "N$n/rays.log"
done

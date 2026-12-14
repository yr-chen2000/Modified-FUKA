#!/bin/bash -l
#SBATCH --job-name=tilt-readback
#SBATCH --partition=p.sakura
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=20G
#SBATCH --time=00:05:00
#SBATCH --output=final-reader-%j.log
set -eo pipefail
root=/sakura/ptmp/yche/test_tilted
source "$root/env-sakura.sh"
set -u
cd "$root/validation/rotation-20261127"
srun -n8 --cpu-bind=cores "$root/bin/scf_tilted_bhns" cold-N11/data.id --check > default-final-reader.log
srun -n1 --cpu-bind=cores "$root/bin/rays" cold-N11-same-excision/rotated-init.id/fields.dat > same-excision-input-rays.log
for name in cold-N11 cold-N11-same-excision; do
    (cd "$name" && sha256sum cold.info initbin.dat COs/converged*.dat) > "$name-isolated.sha256"
done

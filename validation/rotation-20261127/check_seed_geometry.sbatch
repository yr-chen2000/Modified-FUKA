#!/bin/bash -l
#SBATCH --partition=p.sakura
#SBATCH --job-name=tilt-seed-radius
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:03:00
#SBATCH --output=seed-radius-%j.log
set -eo pipefail
root=/sakura/ptmp/yche/test_tilted
source "$root/env-sakura.sh"
set -u
a="$root/validation/rotation-20261127"
ref=/sakura/ptmp/yche/test4_vs_yogao_N11_20261123/input/seed-N11.dat
srun -n1 "$root/bin/rays" "$ref" > "$a/legacy-input-rays.log"
srun -n1 "$root/bin/rays" "$a/cold-N11/rotated-init.id/fields.dat" > "$a/default-input-rays.log"
sha256sum "$ref" "$a/cold-N11/rotated-init.id/fields.dat" > "$a/input-geometry.sha256"

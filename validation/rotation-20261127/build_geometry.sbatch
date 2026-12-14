#!/bin/bash -l
#SBATCH --partition=p.sakura
#SBATCH --job-name=tilt-seed-build
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=00:10:00
#SBATCH --output=geometry-build-%j.log
set -eo pipefail
cd /sakura/ptmp/yche/test_tilted
area=validation/rotation-20261127
tar -xf "$area/geometry-overlay.tar"
source ./env-sakura.sh
cmake --build build --parallel "$SLURM_CPUS_PER_TASK"
srun --ntasks=1 ctest --test-dir build --output-on-failure
sha256sum bin/prepare_cold bin/make_initbin_bhns bin/scf_tilted_bhns > "$area/geometry-binaries.sha256"

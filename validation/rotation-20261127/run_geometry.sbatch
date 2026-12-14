#!/bin/bash -l
#SBATCH --partition=p.sakura
#SBATCH --job-name=tilted-cold
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=40
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=00:55:00
#SBATCH --output=tilted-cold-%j.log

set -eo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage (from test_tilted): sbatch run_cold.sbatch BINARY.info NEW_RUN_DIRECTORY" >&2
    exit 2
fi
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ ! -f "$root/env-sakura.sh" ]]; then root=${SLURM_SUBMIT_DIR:?submit from test_tilted}; fi
source "$root/env-sakura.sh"
set -u
input=$(realpath -e -- "$1")
run=$(realpath -m -- "$2")
"$root/bin/prepare_cold" "$input" "$run" "$root/eos"
cd "$run"
# Both executables can only see this case's EOS/COs through HOME_KADATH.
export HOME_KADATH="$PWD"
# Stable's default superposition uses its NS shrink and BH background.
export KADATH_INITBIN_SHRINK=1
mapfile -t targets < tilted.args
mapfile -t seed_flags < seed.args
echo "Stage 1: half-space isolated NS and BH, then binary superposition (isolated.log)"
srun --cpu-bind=cores "$root/bin/make_initbin_bhns" cold.info > isolated.log 2>&1
test -s initbin.info && test -s initbin.dat || { echo "Missing newly generated seed" >&2; exit 1; }
echo "Stage 2: full-space Test4 fixed stellar profile (fixed-profile.log)"
# First seven entries are --chi-angles and the six spin inputs; the remaining
# options apply to the free-surface equations only.
srun --cpu-bind=cores "$root/bin/scf_tilted_bhns" initbin.info fixed-profile.id "${targets[@]:0:7}" --fixed-profile "${seed_flags[@]}" > fixed-profile.log 2>&1
echo "Stage 3: full-space Test4 free surface (tilted.log)"
srun --cpu-bind=cores "$root/bin/scf_tilted_bhns" fixed-profile.id data.id "${targets[@]}" > tilted.log 2>&1
echo "Stage 4: read back the full-space archive and check (check.log)"
srun --cpu-bind=cores "$root/bin/scf_tilted_bhns" data.id --check > check.log 2>&1
echo "Finished: $run/data.id"

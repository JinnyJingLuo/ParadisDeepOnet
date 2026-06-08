#!/bin/bash
#SBATCH --job-name=thin_film_loop
#SBATCH --account=jelawad1
#SBATCH --partition=jelawady_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=thin_film_loop_%j.out
#SBATCH --error=thin_film_loop_%j.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PARADIS_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

cd "${PARADIS_DIR}"

if [[ ! -x ./paradisJHU ]]; then
  make
fi

srun ./paradisJHU \
  experiments/constant_stress_thin_film_loop/surface_stress_thin_film_loop.ctrl

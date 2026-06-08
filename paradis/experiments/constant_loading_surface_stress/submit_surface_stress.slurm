#!/bin/bash
#SBATCH --job-name=paradis_surface_stress
#SBATCH --partition=jelawady_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=surface_stress_%j.out
#SBATCH --error=surface_stress_%j.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PARADIS_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

cd "${PARADIS_DIR}"

if [[ ! -x ./paradisJHU ]]; then
  ezmath_dir="../ezmath/"
  casfem_dir="../CASFEM/"

  if [[ ! -d "${ezmath_dir}" && -d "../../paradis-void/ezmath" ]]; then
    ezmath_dir="../../paradis-void/ezmath/"
  fi

  if [[ ! -d "${casfem_dir}" && -d "../../paradis-void/CASFEM" ]]; then
    casfem_dir="../../paradis-void/CASFEM/"
  fi

  make EZMATH_DIR="${ezmath_dir}" CASFEM_DIR="${casfem_dir}"
fi

srun ./paradisJHU \
  experiments/constant_loading_surface_stress/surface_stress_constant_loading.ctrl

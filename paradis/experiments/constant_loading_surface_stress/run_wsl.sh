#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
paradis_dir="$(cd "${script_dir}/../.." && pwd)"

cd "${paradis_dir}"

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

mpirun -np 1 ./paradisJHU \
  experiments/constant_loading_surface_stress/surface_stress_constant_loading.ctrl

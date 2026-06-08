#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
paradis_dir="$(cd "${script_dir}/../.." && pwd)"

cd "${paradis_dir}"

if [[ ! -x ./paradisJHU ]]; then
  make
fi

mpirun -np 1 ./paradisJHU \
  experiments/constant_stress_thin_film_loop/surface_stress_thin_film_loop.ctrl

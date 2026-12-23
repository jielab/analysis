#!/usr/bin/env bash
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /work/sph-huangj/.conda/envs/brics/bin/python /work/sph-huangj/scripts/brics/publication/build.py --root /work/sph-huangj/analysis/brics

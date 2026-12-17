#!/usr/bin/env bash
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /work/sph-huangj/.conda/envs/brics/bin/python /work/sph-huangj/scripts/brics/controls/locus_ablation.py run --traits height --config /work/sph-huangj/scripts/brics/config/brics.yml --analysis-root /work/sph-huangj/analysis/brics --submit local --cores 20 --bootstrap 500

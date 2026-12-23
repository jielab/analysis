#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export WORKFLOW_CORES=1
exec /work/sph-huangj/.conda/envs/brics/bin/python /work/sph-huangj/scripts/brics/f/brics_driver.py worker /work/sph-huangj/analysis/brics/jobs/run height block.stack

#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=3
export OMP_NUM_THREADS=3
export MKL_NUM_THREADS=3
export NUMEXPR_NUM_THREADS=3
export WORKFLOW_CORES=3
exec /work/sph-huangj/.conda/envs/brics/bin/python /work/sph-huangj/scripts/brics/f/brics_driver.py worker /work/sph-huangj/analysis/brics/jobs/run height block.glmnet.constant

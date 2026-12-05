#!/usr/bin/env bash
set -euo pipefail
echo '[stage] height/paper'
export OPENBLAS_NUM_THREADS=8
export OMP_NUM_THREADS=8
export MKL_NUM_THREADS=8
export NUMEXPR_NUM_THREADS=8
export WORKFLOW_CORES=8
/work/sph-huangj/.conda/envs/brics/bin/python /work/sph-huangj/scripts/brics/f/brics_driver.py worker /work/sph-huangj/analysis/brics/paper/jobs/run height paper

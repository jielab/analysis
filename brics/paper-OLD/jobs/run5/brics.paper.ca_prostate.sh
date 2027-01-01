#!/usr/bin/env bash
set -euo pipefail
umask 077
echo '[stage] ca_prostate/paper'
export WORKFLOW_CORES=8
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
/work/sph-huangj/.conda/envs/brics/bin/python /work/sph-huangj/scripts/brics/f/brics_driver.py worker /work/sph-huangj/analysis/brics/paper/jobs/run5 ca_prostate paper

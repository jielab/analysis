#!/usr/bin/env bash
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export WORKFLOW_CORES=20
exec /work/sph-huangj/.conda/envs/brics/bin/python /work/sph-huangj/scripts/brics/controls/run.py worker /work/sph-huangj/analysis/brics/controls/jobs/run2/height.json

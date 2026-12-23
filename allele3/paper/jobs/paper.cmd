#!/usr/bin/env bash
set -euo pipefail
cd -- /work/sph-huangj/scripts/allele3
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR=/work/sph-huangj/analysis/allele3/paper/tmp/matplotlib
exec /work/sph-huangj/.conda/envs/allele3-evolution/bin/python /work/sph-huangj/scripts/allele3/f/paper_workflow.py run --analysis-root /work/sph-huangj/analysis/allele3 --out /work/sph-huangj/analysis/allele3/paper 

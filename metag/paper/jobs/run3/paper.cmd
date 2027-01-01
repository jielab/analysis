#!/usr/bin/env bash
#BSUB -J "metag.paper"
#BSUB -q v3-6t
#BSUB -n 8
#BSUB -R "span[hosts=1] rusage[mem=2048GB/host]"
#BSUB -o /work/sph-huangj/analysis/metag/paper/logs/run3/paper.out
#BSUB -e /work/sph-huangj/analysis/metag/paper/logs/run3/paper.err

set -euo pipefail
export submit="${submit:-hpc}" WORKFLOW_WORKER=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd -- /work/sph-huangj/scripts/metag
exec /work/sph-huangj/software/venvs/metag-20261115/bin/python -B /work/sph-huangj/scripts/metag/f/rank_paper.py --worker /work/sph-huangj/analysis/metag/paper/jobs/run3/request.json

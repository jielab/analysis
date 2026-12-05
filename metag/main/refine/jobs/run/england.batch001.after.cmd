#!/usr/bin/env bash
#BSUB -J "metag.refine.england.batch001.after"
#BSUB -q 38
#BSUB -n 16
#BSUB -R "span[hosts=1] rusage[mem=32GB/host]"
#BSUB -o /work/sph-huangj/analysis/metag/refine/logs/run/england.batch001.after.out
#BSUB -e /work/sph-huangj/analysis/metag/refine/logs/run/england.batch001.after.err

set -euo pipefail
export submit="${submit:-hpc}" WORKFLOW_WORKER=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd -- /work/sph-huangj/scripts/metag
exec /work/sph-huangj/software/venvs/metag-20261115/bin/python -B /work/sph-huangj/scripts/metag/refine/run.py --worker /work/sph-huangj/analysis/metag/refine/jobs/run/england.batch001.after.json

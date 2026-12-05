#!/usr/bin/env bash
#BSUB -J le8.paper.cvd_stroke_i.2
#BSUB -q 33
#BSUB -n 1
#BSUB -R "span[hosts=1]"
#BSUB -o /work/sph-huangj/analysis/le8/paper/jobs/run/logs/paper.cvd_stroke_i.%J.out
#BSUB -e /work/sph-huangj/analysis/le8/paper/jobs/run/logs/paper.cvd_stroke_i.%J.err
set -euo pipefail
umask 077
[[ -n "${LSB_JOBID:-}" ]] || exit 2
[[ ${LSB_DJOB_NUMPROC:-0} -ge 1 ]] || exit 2
source /work/sph-huangj/scripts/0f/0os.sh
# Dependencies: (none)
# Scientific command: /work/sph-huangj/.conda/envs/le8/bin/python3 /work/sph-huangj/scripts/le8/f/manuscript_figures.py --trait-dir /work/sph-huangj/analysis/le8/cvd_stroke_i --biom prot,met
exec /work/sph-huangj/.conda/envs/py311/bin/python3 /work/sph-huangj/scripts/le8/f/le8_scheduler.py worker --plan /work/sph-huangj/analysis/le8/paper/jobs/run/plan.json --key paper.cvd_stroke_i

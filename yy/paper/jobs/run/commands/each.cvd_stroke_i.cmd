#!/usr/bin/env bash
#BSUB -J yy.each.cvd_stroke_i
#BSUB -q 33
#BSUB -n 1
#BSUB -R "span[hosts=1]"
#BSUB -o /work/sph-huangj/analysis/yy/paper/jobs/run/logs/each.cvd_stroke_i.%J.out
#BSUB -e /work/sph-huangj/analysis/yy/paper/jobs/run/logs/each.cvd_stroke_i.%J.err
set -euo pipefail
umask 077
[[ -n "${LSB_JOBID:-}" ]] || exit 2
[[ ${LSB_DJOB_NUMPROC:-0} -ge 1 ]] || exit 2
source /work/sph-huangj/scripts/0f/0os.sh
# Dependencies: (none)
# Scientific command: /work/sph-huangj/.conda/envs/le8/bin/python3 /work/sph-huangj/scripts/yy/f/ehj_tables.py --trait-dir /work/sph-huangj/analysis/yy/cvd_stroke_i --r-bin /work/sph-huangj/scripts/0f/0os.r.sh --bootstrap 1000 --output-dir /work/sph-huangj/analysis/yy/paper/cvd_stroke_i
exec /work/sph-huangj/.conda/envs/py311/bin/python3 /work/sph-huangj/scripts/yy/f/yy_scheduler.py worker --plan /work/sph-huangj/analysis/yy/paper/jobs/run/plan.json --key each.cvd_stroke_i

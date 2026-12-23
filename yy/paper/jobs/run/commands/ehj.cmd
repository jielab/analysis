#!/usr/bin/env bash
#BSUB -J yy.ehj
#BSUB -q 33
#BSUB -n 1
#BSUB -R "span[hosts=1]"
#BSUB -o /work/sph-huangj/analysis/yy/paper/jobs/run/logs/ehj.%J.out
#BSUB -e /work/sph-huangj/analysis/yy/paper/jobs/run/logs/ehj.%J.err
set -euo pipefail
umask 077
[[ -n "${LSB_JOBID:-}" ]] || exit 2
[[ ${LSB_DJOB_NUMPROC:-0} -ge 1 ]] || exit 2
source /work/sph-huangj/scripts/0f/0os.sh
# Dependencies: paper.inputs, each.cvd_cad, each.stroke_i, each.cvd_pad, each.cvd_afib, each.cvd_hfail, each.mi, paper.bwas
# Scientific command: /work/sph-huangj/.conda/envs/le8/bin/python3 /work/sph-huangj/scripts/yy/f/ehj_publish.py --analysis-root /work/sph-huangj/analysis/yy --r-bin /work/sph-huangj/scripts/0f/0os.sh --bootstrap 1000 --layers prot,met,bbc
exec /work/sph-huangj/.conda/envs/py311/bin/python3 /work/sph-huangj/scripts/yy/f/yy_scheduler.py worker --plan /work/sph-huangj/analysis/yy/paper/jobs/run/plan.json --key ehj

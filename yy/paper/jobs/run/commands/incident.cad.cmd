#!/usr/bin/env bash
#BSUB -J yy.incident.cad
#BSUB -q 33
#BSUB -n 20
#BSUB -R "span[hosts=1]"
#BSUB -o /work/sph-huangj/analysis/yy/paper/jobs/run/logs/incident.cad.%J.out
#BSUB -e /work/sph-huangj/analysis/yy/paper/jobs/run/logs/incident.cad.%J.err
set -euo pipefail
umask 077
[[ -n "${LSB_JOBID:-}" ]] || exit 2
[[ ${LSB_DJOB_NUMPROC:-0} -ge 20 ]] || exit 2
source /work/sph-huangj/scripts/0f/0os.sh
# Dependencies: paper.inputs
# Scientific command: /work/sph-huangj/.conda/envs/le8/bin/python3 /work/sph-huangj/scripts/yy/f/cad_incident.py --analysis-root /work/sph-huangj/analysis/yy --ygb-phe /work/sph-huangj/phe/ygb --roster /work/sph-huangj/analysis/yy/tmp/freeze/c1_outer_roster_seed2026.tsv --r-bin /work/sph-huangj/scripts/0f/0os.sh --cores 20 --bootstrap 1000 --supp-template /work/sph-huangj/scripts/yy/f/assets/yy_Supp_before_S13.docx
exec /work/sph-huangj/.conda/envs/py311/bin/python3 /work/sph-huangj/scripts/yy/f/yy_scheduler.py worker --plan /work/sph-huangj/analysis/yy/paper/jobs/run/plan.json --key incident.cad

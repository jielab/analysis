#!/usr/bin/env bash
#BSUB -J yy.cvd_stroke_i
#BSUB -q 33
#BSUB -n 20
#BSUB -R "span[hosts=1]"
#BSUB -o /work/sph-huangj/analysis/yy/jobs/run/logs/aod-focus.cvd_stroke_i.%J.out
#BSUB -e /work/sph-huangj/analysis/yy/jobs/run/logs/aod-focus.cvd_stroke_i.%J.err
set -euo pipefail
umask 077
[[ -n "${LSB_JOBID:-}" ]] || exit 2
[[ ${LSB_DJOB_NUMPROC:-0} -ge 20 ]] || exit 2
source /work/sph-huangj/scripts/0f/0os.sh
# Dependencies: (none)
# Scientific command: /work/sph-huangj/.conda/envs/py311/bin/python3 /work/sph-huangj/scripts/yy/f/yy_scheduler.py aod-focus env LE8_DX_OUTPUT=/work/sph-huangj/analysis/yy/cvd_stroke_i/aod/tmp/run/phenotypes_LOCAL_ONLY.tsv.gz YGB_PYTHON=/work/sph-huangj/.conda/envs/le8/bin/python3 bash /work/sph-huangj/scripts/yy/f/aod.sh --execute --Y cvd_stroke_i --output-dir /work/sph-huangj/analysis/yy/cvd_stroke_i/aod --phenotype-dir /work/sph-huangj/phe/ygb --python /work/sph-huangj/.conda/envs/le8/bin/python3 --rscript /work/sph-huangj/scripts/0f/0os.r.sh --cores 20 --seed 2026 --then env /work/sph-huangj/.conda/envs/le8/bin/python3 /work/sph-huangj/scripts/yy/f/c1_timing_twins.py --trait-dir /work/sph-huangj/analysis/yy/cvd_stroke_i --snapshot /work/sph-huangj/analysis/yy/cvd_stroke_i/aod/tmp/run/phenotypes_LOCAL_ONLY.tsv.gz --ygb-phe /work/sph-huangj/phe/ygb --roster /work/sph-huangj/analysis/yy/tmp/freeze/c1_outer_roster_seed2026.tsv --layers prot,met --r-bin /work/sph-huangj/scripts/0f/0os.r.sh --cores 20 --seed 2026 --bootstrap 1000 --replace TRUE
exec /work/sph-huangj/.conda/envs/py311/bin/python3 /work/sph-huangj/scripts/yy/f/yy_scheduler.py worker --plan /work/sph-huangj/analysis/yy/jobs/run/plan.json --key aod-focus.cvd_stroke_i

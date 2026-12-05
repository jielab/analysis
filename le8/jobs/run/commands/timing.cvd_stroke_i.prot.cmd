#!/usr/bin/env bash
#BSUB -J le8.cvd_stroke_i.prot.excl_any_bplus1.timing.1
#BSUB -q 33
#BSUB -n 20
#BSUB -R "span[hosts=1]"
#BSUB -o /work/sph-huangj/analysis/le8/jobs/run/logs/timing.cvd_stroke_i.prot.%J.out
#BSUB -e /work/sph-huangj/analysis/le8/jobs/run/logs/timing.cvd_stroke_i.prot.%J.err
set -euo pipefail
umask 077
[[ -n "${LSB_JOBID:-}" ]] || exit 2
[[ ${LSB_DJOB_NUMPROC:-0} -ge 20 ]] || exit 2
source /work/sph-huangj/scripts/0f/0os.sh
# Dependencies: icd.cvd_stroke_i.prot.analysis, any.cvd_stroke_i.prot.analysis, ref.cvd_stroke_i.prot.analysis, excl_icd_bplus1.cvd_stroke_i.prot.analysis, excl_ref_bplus1.cvd_stroke_i.prot.analysis, excl_any_bplus1.cvd_stroke_i.prot.analysis
# Scientific command: /work/sph-huangj/.conda/envs/le8/bin/python3 /work/sph-huangj/scripts/le8/f/timing_study.py --layer-dir /work/sph-huangj/analysis/le8/cvd_stroke_i/prot --snapshot /work/sph-huangj/analysis/le8/cvd_stroke_i/aod/tmp/run/phenotypes_LOCAL_ONLY.tsv.gz --ygb-phe /work/sph-huangj/phe/ygb --roster /work/sph-huangj/analysis/le8/tmp/dx_views/excl.any.b+1/tmp/freeze/c1_outer_roster_seed2026.tsv --trait cvd_stroke_i --layer prot --r-bin /work/sph-huangj/scripts/0f/0os.r.sh --dates icd,any,ref,excl.icd.b+1,excl.ref.b+1,excl.any.b+1 --cores 20
exec /work/sph-huangj/.conda/envs/py311/bin/python3 /work/sph-huangj/scripts/le8/f/le8_scheduler.py worker --plan /work/sph-huangj/analysis/le8/jobs/run/plan.json --key timing.cvd_stroke_i.prot

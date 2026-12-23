#!/usr/bin/env bash
#BSUB -J yy.paper.bwas
#BSUB -q 33
#BSUB -n 1
#BSUB -R "span[hosts=1]"
#BSUB -o /work/sph-huangj/analysis/yy/paper/jobs/run/logs/paper.bwas.%J.out
#BSUB -e /work/sph-huangj/analysis/yy/paper/jobs/run/logs/paper.bwas.%J.err
set -euo pipefail
umask 077
[[ -n "${LSB_JOBID:-}" ]] || exit 2
[[ ${LSB_DJOB_NUMPROC:-0} -ge 1 ]] || exit 2
source /work/sph-huangj/scripts/0f/0os.sh
# Dependencies: paper.inputs
# Scientific command: /work/sph-huangj/.conda/envs/le8/bin/python3 /work/sph-huangj/scripts/yy/f/bwas_publication.py publish '[{"book":"/work/sph-huangj/analysis/yy/cvd_cad/bwas/CAD_BWAS.xlsx","parents":["trait.cvd_cad"],"plan":"/work/sph-huangj/analysis/yy/jobs/run/plan.json","plan_sha256":"f78fbaca8f0c2137b5fe50607ea747e4715f33a949d379a50ec271aef3b7367a","trait":"cvd_cad"},{"book":"/work/sph-huangj/analysis/yy/stroke_i/bwas/stroke_i_BWAS.xlsx","parents":["trait.stroke_i"],"plan":"/work/sph-huangj/analysis/yy/jobs/run/plan.json","plan_sha256":"f78fbaca8f0c2137b5fe50607ea747e4715f33a949d379a50ec271aef3b7367a","trait":"stroke_i"},{"book":"/work/sph-huangj/analysis/yy/cvd_pad/bwas/cvd_pad_BWAS.xlsx","parents":["trait.cvd_pad"],"plan":"/work/sph-huangj/analysis/yy/jobs/run/plan.json","plan_sha256":"f78fbaca8f0c2137b5fe50607ea747e4715f33a949d379a50ec271aef3b7367a","trait":"cvd_pad"},{"book":"/work/sph-huangj/analysis/yy/cvd_afib/bwas/cvd_afib_BWAS.xlsx","parents":["trait.cvd_afib"],"plan":"/work/sph-huangj/analysis/yy/jobs/run/plan.json","plan_sha256":"f78fbaca8f0c2137b5fe50607ea747e4715f33a949d379a50ec271aef3b7367a","trait":"cvd_afib"},{"book":"/work/sph-huangj/analysis/yy/cvd_hfail/bwas/cvd_hfail_BWAS.xlsx","parents":["trait.cvd_hfail"],"plan":"/work/sph-huangj/analysis/yy/jobs/run/plan.json","plan_sha256":"f78fbaca8f0c2137b5fe50607ea747e4715f33a949d379a50ec271aef3b7367a","trait":"cvd_hfail"},{"book":"/work/sph-huangj/analysis/yy/mi/bwas/mi_BWAS.xlsx","parents":["trait.mi"],"plan":"/work/sph-huangj/analysis/yy/jobs/run/plan.json","plan_sha256":"f78fbaca8f0c2137b5fe50607ea747e4715f33a949d379a50ec271aef3b7367a","trait":"mi"}]' /work/sph-huangj/analysis/yy prot,met,bbc full
exec /work/sph-huangj/.conda/envs/py311/bin/python3 /work/sph-huangj/scripts/yy/f/yy_scheduler.py worker --plan /work/sph-huangj/analysis/yy/paper/jobs/run/plan.json --key paper.bwas

#!/usr/bin/env bash
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /work/sph-huangj/.conda/envs/brics/bin/python /work/sph-huangj/scripts/brics/f/brics_driver.py summary /work/sph-huangj/analysis/brics/paper/jobs/run2 asthma bip ca_breast cd cvd_afib cvd_cad ldl stroke_i t2dm

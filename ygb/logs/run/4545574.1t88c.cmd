#!/bin/bash -l
#BSUB -q 1t88c
#BSUB -n 24
#BSUB -R "span[hosts=1] rusage[mem=80GB/host]"
#BSUB -W 24:00
#BSUB -J ygb.gen.ref-allele.hap
#BSUB -o "/work/sph-huangj/analysis/ygb/gen/ref-allele/hap/logs/run/worker.out"
#BSUB -e "/work/sph-huangj/analysis/ygb/gen/ref-allele/hap/logs/run/worker.err"
set -euo pipefail
cd /work/sph-huangj/scripts/ygb
export SCRIPTS_ROOT=/work/sph-huangj/scripts
export DIR_WORK=/work/sph-huangj
export DIR_DAT=/work/sph-huangj
export DIR_BIG=/work/sph-huangj/data
export DIR_DATA=/work/sph-huangj/data
export DIR_TMP=/work/sph-huangj
export DIR_SCRATCH=/work/sph-huangj
export DIR_SOFTWARE=/work/sph-huangj/software
export DIR_FILES=/work/sph-huangj/files
export DIR_PHE=/work/sph-huangj/phe
export DIR_YGB=/work/sph-huangj/phe/ygb
export DIR_YGB_RAW=/work/sph-huangj/phe/ygb/rap/raw
export DIR_ANALYSIS=/work/sph-huangj/analysis
export DIR_ANNOT=/work/sph-huangj/data/annot
export DIR_GEN=/work/sph-huangj/data/gen
export DIR_GWAS=/work/sph-huangj/data/gwas
export DIR_LD=/work/sph-huangj/data/LD
export DIR_METAG=/work/sph-huangj/data/metag
export DIR_RUNTIME_TMP=/work/sph-huangj/tmp
export DIR_HOME=/work/sph-huangj
export ANALYSIS_ROOT=/work/sph-huangj/analysis
export WORKFLOW_RSCRIPT=/work/sph-huangj/scripts/0f/0os.sh
export WORKFLOW_R_LIBS_USER=/work/sph-huangj/.conda/envs/le8/lib/R/library:/work/sph-huangj/.conda/envs/gu/lib/R/library
export OS_R_BIN=/work/sph-huangj/.conda/envs/R4.5.3/bin
export OS_R_HPC=/work/sph-huangj/.conda/envs/R4.5.3/bin/R
export OS_RSCRIPT_HPC=/work/sph-huangj/.conda/envs/R4.5.3/bin/Rscript
export HPC_CPU_QUEUE=33
export HPC_GPU_QUEUE=4a100-40
export HPC_MEDIUM_QUEUE=38
export HPC_HIGHMEM_QUEUE=1t81c
export HPC_HUGEMEM_QUEUE=v3-6t
export JOB_HOURS=120
export LOCAL_ONLY_MARK=🈲
export HPC_HOST=172.18.6.12
export HPC_PORT=18188
export HPC_USER=sph-huangj
export HPC_ROOT=/work/sph-huangj
export WORKFLOW_NEEDS_R=0
export PYTHON_BIN=/work/sph-huangj/.conda/envs/ygb-impute/bin/python
export SHARED_PYTHON=/work/sph-huangj/.conda/envs/ygb-impute/bin/python
export IMP_ENV=/work/sph-huangj/.conda/envs/ygb-impute
export IMP_FASTA37=/work/sph-huangj/data/gen/1hgp/37/fasta/GRCH37.fasta.gz
export IMP_FASTA38=/work/sph-huangj/data/gen/1hgp/38/fasta/GRCH38.fasta.gz
export PLINK2=/work/sph-huangj/software/bin/plink2
export submit=hpc
export SUBMIT=hpc
export jobs_N=1
export SUBMIT_WAIT=TRUE
export WORKFLOW_CORES=20
export YGB_THREADS=20
export YGB_SLOTS=24
export YGB_MEMORY_GIB=80
export YGB_QUEUE=1t88c
export YGB_WALLTIME=24:00
export YGB_PYTHON=/work/sph-huangj/.conda/envs/ygb-impute/bin/python
export YGB_RSCRIPT=/work/sph-huangj/scripts/0f/0os.sh
export WORKFLOW_WORKER=1 SCRIPT_CONSOLE_ACTIVE=1
[[ -n ${LSB_JOBID:-} ]] || { echo "Submit this .cmd with bsub" >&2; exit 2; }
(( ${LSB_DJOB_NUMPROC:-0} >= 24 )) || { echo "Insufficient allocated CPU slots" >&2; exit 2; }
source /work/sph-huangj/scripts/0f/0os.sh
exec bash /work/sph-huangj/scripts/ygb/gen.sh --execute ref-allele --dir-in /work/sph-huangj/data/gen/ygb/37/hap.bgen🈲 --gen-format bgen --dir-out /work/sph-huangj/data/gen/ygb/37/hap --grch 37 --ref-fasta /work/sph-huangj/data/gen/1hgp/37/fasta/GRCH37.fasta.gz --hap-typ-ref /work/sph-huangj/data/gen/ygb/37/typ --replace TRUE --chr 21\,22

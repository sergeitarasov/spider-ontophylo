#!/bin/bash
#SBATCH --account=project_2004996
#SBATCH --partition=small
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --job-name=spider-collect
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
set -eo pipefail
export CSC_ENV_INIT_NON_INTERACTIVE=yes
source /etc/profile.d/zz-csc-env.sh
module load r-env/461
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
Rscript --vanilla analyses/reconstruction/03_collect.R "$1" "$2"
if [[ "$2" == maps ]]; then
  Rscript --vanilla analyses/reconstruction/04_summarize.R "$1"
  Rscript --vanilla analyses/reconstruction/07_group_sensitivity.R "$1"
fi

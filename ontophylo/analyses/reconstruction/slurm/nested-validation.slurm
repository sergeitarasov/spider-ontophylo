#!/bin/bash
#SBATCH --account=project_2004996
#SBATCH --partition=small
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=02:00:00
#SBATCH --job-name=spider-nested-validation
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err
set -eo pipefail
export CSC_ENV_INIT_NON_INTERACTIVE=yes
source /etc/profile.d/zz-csc-env.sh
module load r-env/461
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
if [[ "${1:-run}" == collect ]]; then
  Rscript --vanilla analyses/reconstruction/12_validate_nested_fits.R collect
else
  Rscript --vanilla analyses/reconstruction/12_validate_nested_fits.R run "$SLURM_ARRAY_TASK_ID"
fi

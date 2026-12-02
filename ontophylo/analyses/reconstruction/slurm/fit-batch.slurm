#!/bin/bash
#SBATCH --account=project_2004996
#SBATCH --partition=small
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=12:00:00
#SBATCH --job-name=spider-fit-batch
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err
set -eo pipefail
export CSC_ENV_INIT_NON_INTERACTIVE=yes
source /etc/profile.d/zz-csc-env.sh
module load r-env/461
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
dataset="$1"
characters=$(python3 - "results/reconstruction/$dataset/fit-batches.csv" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv,sys
for row in csv.DictReader(open(sys.argv[1])):
    if int(row['batch_id'])==int(sys.argv[2]):print(row['character_id'])
PY
)
failed=0
while IFS= read -r character_id; do
  if [[ -z "$character_id" ]]; then continue; fi
  if ! Rscript --vanilla analyses/reconstruction/02_fit_character.R "$dataset" "$character_id"; then
    failed=1
  fi
done <<< "$characters"
exit "$failed"

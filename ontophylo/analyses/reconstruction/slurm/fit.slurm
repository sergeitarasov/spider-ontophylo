#!/bin/bash
#SBATCH --account=project_2004996
#SBATCH --partition=small
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=08:00:00
#SBATCH --job-name=spider-fit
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
scope="${2:-full}"
jobs="results/reconstruction/$dataset/fit-jobs.csv"
if [[ "$scope" == pilot ]]; then jobs="results/reconstruction/$dataset/pilot-jobs.csv"; fi
character_id=$(python3 - "$jobs" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv,sys
rows=list(csv.DictReader(open(sys.argv[1])))
print(rows[int(sys.argv[2])-1]['character_id'])
PY
)
Rscript --vanilla analyses/reconstruction/02_fit_character.R "$dataset" "$character_id"
if [[ "$scope" == pilot ]]; then
  Rscript --vanilla analyses/reconstruction/03_map_character.R "$dataset" "$character_id" pilot
fi

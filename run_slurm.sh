#!/bin/bash
#SBATCH --job-name=cic_kernel_test
#SBATCH --output=cic_%A_%a.log
#SBATCH --error=cic_%A_%a.err
#SBATCH --array=1-7%1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem-per-cpu=4gb
#SBATCH --time=2-00:00:00

# Submit from the repository root: sbatch run_slurm.sh
# The seven stages of run_simulations.R run one after another (%1), because stage 6
# reads the results of stage 1 and stage 7 reads those of stages 1, 2, 4 and 6.
# To run one stage only: sbatch --array=3 run_slurm.sh
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit with sbatch from the repository root}"
# On HiPerGator, load R. Another site can set R_MODULE; if Rscript is already on PATH
# and no module command exists, that R is used.
if type module >/dev/null 2>&1; then
  module load "${R_MODULE:-R}"
fi
command -v Rscript >/dev/null || { echo "Rscript is not on PATH" >&2; exit 1; }
export SIM_CORES="${SIM_CORES:-${SLURM_CPUS_PER_TASK:-40}}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
export TMPDIR="${PWD}/tmp/${SLURM_JOB_ID:-local}"; mkdir -p "$TMPDIR"
Rscript --vanilla run_simulations.R full "${SLURM_ARRAY_TASK_ID:?Missing array task ID}"

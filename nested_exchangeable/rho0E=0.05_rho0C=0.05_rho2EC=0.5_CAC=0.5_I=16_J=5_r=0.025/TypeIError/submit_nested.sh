#!/bin/bash
#SBATCH --mail-type=ALL
#SBATCH --mail-user=qianzhe.sun@yale.edu
#SBATCH --job-name=SWD-CEA-NestedExchangeable-MainSettings-TypeIError
#SBATCH --partition=day
#SBATCH --account=pi_fl426
#SBATCH --mem=4g
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --array=1-2000%1000
#SBATCH --requeue
#SBATCH -o /home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable/rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.5_I=16_J=5_r=0.025/TypeIError/rds_out/out/slurm_%A_%a.out

set -euo pipefail

# --- load R & user lib ---
module load R/4.4.2-gfbf-2024a
export R_LIBS_USER="/home/qs78/R/libs/"
mkdir -p "$R_LIBS_USER"

# --- SAFE: decide threads BEFORE any use; never reference OMP_* until assigned ---
THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OMP_NUM_THREADS="$THREADS"
export OPENBLAS_NUM_THREADS="$THREADS"
export MKL_NUM_THREADS="$THREADS"
export NUMEXPR_NUM_THREADS="$THREADS"
export VECLIB_MAXIMUM_THREADS="$THREADS"

# --- paths & args (define BEFORE echo; avoid -u trap) ---
SCRIPT_DIR="/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable/rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.5_I=16_J=5_r=0.025/TypeIError"
SIM_SCRIPT="${SCRIPT_DIR}/nested_sim_chunk.R"
OUT_DIR="${SCRIPT_DIR}/rds_out"
NSIM_TOTAL=2000
SEED0=123
LAMBDA=1000
ALPHA=0.05
R_BOOT_TSB=200

# --- now it's safe to echo them ---
echo "[SLURM] JobID=${SLURM_JOB_ID:-NA} ArrayTaskID=${SLURM_ARRAY_TASK_ID:-NA} of ${SLURM_ARRAY_TASK_COUNT:-NA}"
echo "[SLURM] Using R_LIBS_USER=${R_LIBS_USER}"
echo "[SLURM] Threads=${OMP_NUM_THREADS}"
echo "[SLURM] Output dir: ${OUT_DIR}"

mkdir -p "${OUT_DIR}"
cd "${SCRIPT_DIR}"

# run
Rscript "${SIM_SCRIPT}" \
  --nsim_total="${NSIM_TOTAL}" \
  --seed0="${SEED0}" \
  --lambda="${LAMBDA}" \
  --alpha="${ALPHA}" \
  --R_boot_tsb="${R_BOOT_TSB}" \
  --out_dir="${OUT_DIR}"
  
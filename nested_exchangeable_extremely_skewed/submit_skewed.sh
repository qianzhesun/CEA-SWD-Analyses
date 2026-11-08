#!/bin/bash
#SBATCH --job-name=CEA-Nested-ExtremelySkewed
#SBATCH --partition=day
#SBATCH --account=pi_fl426
#SBATCH --mem=3G
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --array=1-2000%1000
#SBATCH --requeue
#SBATCH --mail-type=ALL
#SBATCH --mail-user=qianzhe.sun@yale.edu
#SBATCH --output=/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable_extremely_skewed/main_setting/slurm_out/slurm_%A_%a.out
#SBATCH --error=/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable_extremely_skewed/main_setting/slurm_out/slurm_%A_%a.err

set -euo pipefail

# =========================================================
# 1. Load R and define user library
# =========================================================
module purge
module load R/4.4.2-gfbf-2024a

export R_LIBS_USER="/home/qs78/R/libs"
mkdir -p "${R_LIBS_USER}"


# =========================================================
# 2. Restrict numerical-library threads
# =========================================================
THREADS="${SLURM_CPUS_PER_TASK:-1}"

export OMP_NUM_THREADS="${THREADS}"
export OPENBLAS_NUM_THREADS="${THREADS}"
export MKL_NUM_THREADS="${THREADS}"
export NUMEXPR_NUM_THREADS="${THREADS}"
export VECLIB_MAXIMUM_THREADS="${THREADS}"


# =========================================================
# 3. Paths
# =========================================================
SCRIPT_DIR="/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable_extremely_skewed"

SIM_SCRIPT="${SCRIPT_DIR}/skewed_sim_chunk.R"

MAIN_OUTPUT_DIR="${SCRIPT_DIR}/main_setting"

RDS_OUTPUT_DIR="${MAIN_OUTPUT_DIR}/rds_out"

VALIDATION_DIR="${MAIN_OUTPUT_DIR}/dgp_validation"

SLURM_OUTPUT_DIR="${MAIN_OUTPUT_DIR}/slurm_out"


# =========================================================
# 4. Simulation settings
# =========================================================
NSIM_TOTAL=2000
SEED0=123
LAMBDA=1000
ALPHA=0.05
R_BOOT_TSB=200
VALIDATE_REPS=500

# =========================================================
# 5. Create output directories
# =========================================================
mkdir -p "${RDS_OUTPUT_DIR}"
mkdir -p "${VALIDATION_DIR}"
mkdir -p "${SLURM_OUTPUT_DIR}"


# =========================================================
# 6. Check that the R script exists
# =========================================================
if [[ ! -f "${SIM_SCRIPT}" ]]; then
    echo "[ERROR] R script not found:"
    echo "${SIM_SCRIPT}"
    exit 1
fi

# =========================================================
# 7. Run DGP validation only in array task 1
# This prevents all 2000 tasks from simultaneously generating
# and overwriting the same distribution figure and CSV files.
# =========================================================
if [[ "${SLURM_ARRAY_TASK_ID}" -eq 1 ]]; then
    VALIDATE_DGP=1
else
    VALIDATE_DGP=0
fi

# =========================================================
# 8. Job information
# =========================================================
echo "========================================================="
echo "[SLURM] Scenario 3: Nested exchangeable skewed costs"
echo "========================================================="

echo "[SLURM] Job ID              : ${SLURM_JOB_ID:-NA}"
echo "[SLURM] Array task ID       : ${SLURM_ARRAY_TASK_ID:-NA}"
echo "[SLURM] Array task count    : ${SLURM_ARRAY_TASK_COUNT:-NA}"
echo "[SLURM] CPU threads         : ${THREADS}"

echo "[SLURM] R executable        : $(which Rscript)"
echo "[SLURM] R library           : ${R_LIBS_USER}"
echo "[SLURM] R script            : ${SIM_SCRIPT}"

echo "[SLURM] Main output         : ${MAIN_OUTPUT_DIR}"
echo "[SLURM] RDS output          : ${RDS_OUTPUT_DIR}"
echo "[SLURM] Validation output   : ${VALIDATION_DIR}"

echo "[SLURM] Total simulations   : ${NSIM_TOTAL}"
echo "[SLURM] Seed                : ${SEED0}"
echo "[SLURM] Lambda              : ${LAMBDA}"
echo "[SLURM] Alpha               : ${ALPHA}"
echo "[SLURM] TSB bootstrap       : ${R_BOOT_TSB}"

echo "[SLURM] Validate DGP        : ${VALIDATE_DGP}"
echo "[SLURM] Validation datasets : ${VALIDATE_REPS}"

echo "========================================================="


# =========================================================
# 9. Move to code directory
# =========================================================
cd "${SCRIPT_DIR}"

# =========================================================
# 10. Run Scenario 3 simulation
# =========================================================
Rscript "${SIM_SCRIPT}" \
    --nsim_total="${NSIM_TOTAL}" \
    --seed0="${SEED0}" \
    --lambda="${LAMBDA}" \
    --alpha="${ALPHA}" \
    --R_boot_tsb="${R_BOOT_TSB}" \
    --validate_dgp="${VALIDATE_DGP}" \
    --validate_reps="${VALIDATE_REPS}" \
    --validation_dir="${VALIDATION_DIR}" \
    --out_dir="${RDS_OUTPUT_DIR}"


# =========================================================
# 11. Completion message
# =========================================================
echo "========================================================="
echo "[SLURM] Task ${SLURM_ARRAY_TASK_ID} completed successfully."
echo "[SLURM] Output directory: ${RDS_OUTPUT_DIR}"
echo "========================================================="

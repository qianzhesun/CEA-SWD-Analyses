#!/bin/bash
#SBATCH --mail-type=ALL
#SBATCH --mail-user=qianzhe.sun@yale.edu
#SBATCH --job-name=swd_aggregate_GEE
#SBATCH --partition=devel
#SBATCH --account=pi_fl426
#SBATCH --mem=2g
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH -o slurm_%j.out

set -euo pipefail

module purge
module load R/4.4.2-gfbf-2024a        
export R_LIBS_USER="/home/qs78/R/libs/"
mkdir -p "$R_LIBS_USER"

Rscript /home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable_extremely_skewed/GEE_scaled/nested_aggregate_GEE.R \
        /home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable_extremely_skewed/GEE_scaled/rds_out
        
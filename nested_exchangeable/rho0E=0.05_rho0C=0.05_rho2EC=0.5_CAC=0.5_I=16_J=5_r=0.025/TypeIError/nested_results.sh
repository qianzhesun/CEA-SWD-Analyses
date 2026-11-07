#!/bin/bash
#SBATCH --mail-type=ALL
#SBATCH --mail-user=qianzhe.sun@yale.edu
#SBATCH --job-name=nested_aggregate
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

Rscript /home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable/rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.5_I=16_J=5_r=0.025/TypeIError/nested_aggregate.R \
        /home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable/rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.5_I=16_J=5_r=0.025/TypeIError/rds_out
        
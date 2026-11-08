#!/bin/bash
#SBATCH --mail-type=ALL
#SBATCH --mail-user=qianzhe.sun@yale.edu
#SBATCH --job-name=swd_aggregate
#SBATCH --partition=scavenge
#SBATCH --account=li_fan
#SBATCH --mem=2g
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH -o slurm_%j.out

set -euo pipefail

module purge                  
module load R/4.3.2            

export R_LIBS_USER="/home/qs78/R/libs/"
mkdir -p "$R_LIBS_USER"


Rscript /gpfs/gibbs/project/li_fan/qs78/CEA-SWD-Project/Final_version/swd_aggregate_GEE.R \
        /gpfs/gibbs/project/li_fan/qs78/CEA-SWD-Project/Final_version/rds_out
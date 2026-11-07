#!/usr/bin/env Rscript

# =========================================================
#  Aggregate all chunk RDS files and compute final metrics
#  Metrics per model: Used, Mean(est), SD(est), Mean(model SE),
#                     Bias, RMSE, Coverage, CI Width
# =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

args <- commandArgs(TRUE)
OUT_DIR <- if (length(args)) args[1] else "/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable/rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.5_I=32_J=5_r=0.025/TSB-PP"

files <- list.files(OUT_DIR, pattern = "^chunk_task\\d+_of\\d+\\.rds$", full.names = TRUE)
if (!length(files)) stop("No chunk RDS files found in: ", OUT_DIR)

all_res <- lapply(files, readRDS)
meta0 <- all_res[[1]]$meta
inb_true <- meta0$inb_true

df <- do.call(rbind, lapply(all_res, function(x) x$results))
df_ok <- df %>% filter(ok)

I    <- meta0$datagen_args$n       # number of clusters
df_t <- I - 2                      # Degree of freedom
tcrit <- qt(1 - meta0$alpha/2, df = df_t)

summ <- df_ok %>%
  group_by(model) %>%
  summarise(
    Used          = n(),
    EstMean       = mean(inb, na.rm = TRUE),

    # Empirical standard deviation (Monte Carlo SD)
    EmpSD         = sd(inb, na.rm = TRUE),

    # The mean standard error given by the model
    MeanSE_Model  = mean(se, na.rm = TRUE),

    # Relative bias
    RelBias       = (mean(inb, na.rm = TRUE) - inb_true) / inb_true,

    RMSE          = sqrt(mean((inb - inb_true)^2, na.rm = TRUE)),
    Coverage_z      = mean(ci_l <= inb_true & inb_true <= ci_u, na.rm = TRUE),
    CI_Width_z      = mean(ci_u - ci_l, na.rm = TRUE),
    
    Coverage_t    = mean(abs(inb - inb_true) <= tcrit * se, na.rm = TRUE),
    CI_Width_t    = mean(2 * tcrit * se, na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  arrange(model)
  

cat("========== Simulation Summary ==========\n")
print(as.data.frame(summ))

cat("\nTrue INB:", inb_true, "\n")
cat("Total rows:", nrow(df), " | Used OK rows:", nrow(df_ok), "\n")

out_csv <- file.path(OUT_DIR, "final_summary.csv")
write_csv(summ, out_csv)
cat("[INFO] Saved:", out_csv, "\n")
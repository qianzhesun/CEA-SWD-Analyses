#!/usr/bin/env Rscript

# =========================================================
#  Aggregate all chunk RDS files and compute final metrics
#  Metrics per model (CR3) + model__naive:
#    Used, Mean(est), SD(est), Mean(model SE),
#    RelBias, RMSE, Coverage_z, CI_Width_z, Coverage_t, CI_Width_t
# =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

args <- commandArgs(TRUE)
OUT_DIR <- if (length(args)) args[1] else "/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable/rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.8_I=16_J=5_r=0.025/GEE_scaled"

files <- list.files(OUT_DIR, pattern = "^chunk_task\\d+_of\\d+\\.rds$", full.names = TRUE)
if (!length(files)) stop("No chunk RDS files found in: ", OUT_DIR)

all_res <- lapply(files, readRDS)
meta0 <- all_res[[1]]$meta
inb_true <- meta0$inb_true
alpha <- meta0$alpha

df <- do.call(rbind, lapply(all_res, function(x) x$results))

# keep only finite rows (ok was defined based on both se and se_naive in your chunk code)
df_ok <- df %>% filter(ok)

# --- df for CR3 ---
df_cr3 <- df_ok %>%
  transmute(
    model = paste0(as.character(model), "_scaled"),
    inb = inb,
    se = se,
    ci_l = ci_l,
    ci_u = ci_u
  )

# --- df for naive (model-based) ---
df_naive <- df_ok %>%
  transmute(
    model = paste0(as.character(model), "_naive"),
    inb = inb,                 # same point estimate
    se = se_naive,
    ci_l = ci_l_naive,
    ci_u = ci_u_naive
  )

df_all <- bind_rows(df_cr3, df_naive)

# df for t critical: use I-2 with I = number of clusters
I <- meta0$datagen_args$n
df_t <- I - 2
tcrit <- qt(1 - alpha/2, df = df_t)

summ <- df_all %>%
  group_by(model) %>%
  summarise(
    Used         = sum(is.finite(inb) & is.finite(se) & is.finite(ci_l) & is.finite(ci_u)),
    EstMean      = mean(inb, na.rm = TRUE),
    EmpSD        = sd(inb, na.rm = TRUE),
    MeanSE_Model = mean(se, na.rm = TRUE),
    RelBias      = (mean(inb, na.rm = TRUE) - inb_true) / inb_true,
    RMSE         = sqrt(mean((inb - inb_true)^2, na.rm = TRUE)),

    Coverage_z   = mean(ci_l <= inb_true & inb_true <= ci_u, na.rm = TRUE),
    CI_Width_z   = mean(ci_u - ci_l, na.rm = TRUE),

    Coverage_t   = mean(abs(inb - inb_true) <= tcrit * se, na.rm = TRUE),
    CI_Width_t   = mean(2 * tcrit * se, na.rm = TRUE),

    .groups = "drop"
  ) %>%
  arrange(model)

cat("========== Simulation Summary (CR3 + NAIVE) ==========\n")
print(as.data.frame(summ))

cat("\nTrue INB:", inb_true, "\n")
cat("Total rows:", nrow(df), " | Used OK rows:", nrow(df_ok), "\n")
cat("Clusters I:", I, " | t df:", df_t, " | alpha:", alpha, "\n")

out_csv <- file.path(OUT_DIR, "final_summary.csv")
write_csv(summ, out_csv)
cat("[INFO] Saved:", out_csv, "\n")

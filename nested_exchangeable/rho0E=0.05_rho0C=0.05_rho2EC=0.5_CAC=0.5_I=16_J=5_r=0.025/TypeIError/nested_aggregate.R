#!/usr/bin/env Rscript

# =========================================================
#  Aggregate all chunk RDS files and compute final metrics
#
#  Type I error setting: true INMB = 0
#
#  Metrics per model:
#    Used
#    Mean(est)
#    SD(est)
#    Mean(model SE)
#    Bias
#    RMSE
#    Coverage
#    CI Width
#    Type I Error
#
#  Type I error:
#    proportion of simulations in which the 95% CI
#    does NOT contain the true INMB (= 0)
# =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# ---------------------------------------------------------
# 1) Input directory
# ---------------------------------------------------------
args <- commandArgs(TRUE)

OUT_DIR <- if (length(args)) {
  args[1]
} else {
  "/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable/rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.5_I=16_J=5_r=0.025/TypeIError"
}

# ---------------------------------------------------------
# 2) Read all chunk RDS files
# ---------------------------------------------------------
files <- list.files(
  OUT_DIR,
  pattern = "^chunk_task\\d+_of\\d+\\.rds$",
  full.names = TRUE
)

if (!length(files)) {
  stop("No chunk RDS files found in: ", OUT_DIR)
}

all_res <- lapply(files, readRDS)

# Use metadata from the first chunk
meta0 <- all_res[[1]]$meta
inb_true <- meta0$inb_true

# ---------------------------------------------------------
# 3) Check that this is a Type I error simulation
# ---------------------------------------------------------
# Under H0:
# beta1 = lambda * alpha1 - gamma1 = 0

if (!is.finite(inb_true) || abs(inb_true) > 1e-10) {
  stop(
    "This is not a null simulation: inb_true = ",
    inb_true,
    ". Type I error should be computed under true INMB = 0."
  )
}

cat("[INFO] True INB =", inb_true, "\n")

# ---------------------------------------------------------
# 4) Combine simulation results
# ---------------------------------------------------------
df <- do.call(
  rbind,
  lapply(all_res, function(x) x$results)
)

# Only use simulations with valid estimates / SE / CI
df_ok <- df %>%
  filter(ok)

# ---------------------------------------------------------
# 5) t_(I-2) critical value
# ---------------------------------------------------------
I <- meta0$datagen_args$n   # number of clusters

df_t <- I - 2               # degrees of freedom

tcrit <- qt(
  1 - meta0$alpha / 2,
  df = df_t
)

cat("[INFO] Number of clusters I =", I, "\n")
cat("[INFO] t degrees of freedom =", df_t, "\n")
cat("[INFO] t critical value =", tcrit, "\n")

# ---------------------------------------------------------
# 6) Compute final simulation metrics
# ---------------------------------------------------------
summ <- df_ok %>%
  group_by(model) %>%
  summarise(
    
    # Number of successfully analyzed simulations
    Used = n(),
    
    # -----------------------------------------------------
    # Point estimator
    # -----------------------------------------------------
    EstMean = mean(
      inb,
      na.rm = TRUE
    ),
    
    # Empirical Monte Carlo SD of the estimator
    EmpSD = sd(
      inb,
      na.rm = TRUE
    ),
    
    # Mean model/bootstrap estimated SE
    MeanSE_Model = mean(
      se,
      na.rm = TRUE
    ),
    
    # -----------------------------------------------------
    # Bias
    # -----------------------------------------------------
    # Under the null inb_true = 0.
    # Relative bias is undefined, so report ordinary bias.
    Bias = mean(
      inb,
      na.rm = TRUE
    ) - inb_true,
    
    # -----------------------------------------------------
    # RMSE
    # -----------------------------------------------------
    RMSE = sqrt(
      mean(
        (inb - inb_true)^2,
        na.rm = TRUE
      )
    ),
    
    # -----------------------------------------------------
    # Main CI stored in the simulation output
    #
    # LMM:     Normal CI
    # GEE:     Normal CI with CR3 SE
    # TSB:     BCa CI
    # TSB-PP:  BCa CI
    #
    # The variable name Coverage_z is retained here to
    # remain consistent with the previous summary script.
    # -----------------------------------------------------
    Coverage_z = mean(
      ci_l <= inb_true &
        inb_true <= ci_u,
      na.rm = TRUE
    ),
    
    CI_Width_z = mean(
      ci_u - ci_l,
      na.rm = TRUE
    ),
    
    # Type I error:
    # reject H0 if CI does not contain true INMB = 0
    TypeI_z = mean(
      ci_l > inb_true |
        ci_u < inb_true,
      na.rm = TRUE
    ),
    
    # -----------------------------------------------------
    # t_(I-2)-based interval
    # -----------------------------------------------------
    Coverage_t = mean(
      abs(inb - inb_true) <=
        tcrit * se,
      na.rm = TRUE
    ),
    
    CI_Width_t = mean(
      2 * tcrit * se,
      na.rm = TRUE
    ),
    
    # Type I error for t_(I-2) interval
    TypeI_t = mean(
      abs(inb - inb_true) >
        tcrit * se,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) %>%
  arrange(model)

# ---------------------------------------------------------
# 7) Add convergence / usage information
# ---------------------------------------------------------
total_by_model <- df %>%
  group_by(model) %>%
  summarise(
    Total = n(),
    .groups = "drop"
  )

summ <- summ %>%
  left_join(
    total_by_model,
    by = "model"
  ) %>%
  mutate(
    Convergence_Rate = Used / Total
  ) %>%
  select(
    model,
    Total,
    Used,
    Convergence_Rate,
    EstMean,
    EmpSD,
    MeanSE_Model,
    Bias,
    RMSE,
    Coverage_z,
    CI_Width_z,
    TypeI_z,
    Coverage_t,
    CI_Width_t,
    TypeI_t
  )

# ---------------------------------------------------------
# 8) Print results
# ---------------------------------------------------------
cat("\n")
cat("========== Type I Error Simulation Summary ==========\n")

print(
  as.data.frame(summ)
)

cat("\n")
cat("True INB:", inb_true, "\n")
cat("Number of clusters:", I, "\n")
cat("t degrees of freedom:", df_t, "\n")

cat(
  "Total rows:", nrow(df),
  " | Used OK rows:", nrow(df_ok),
  "\n"
)

# ---------------------------------------------------------
# 9) Consistency check
# ---------------------------------------------------------
# For a null simulation:
#
# Type I error = 1 - Coverage
#
# These differences should be essentially zero.

check <- summ %>%
  mutate(
    Check_z = TypeI_z - (1 - Coverage_z),
    Check_t = TypeI_t - (1 - Coverage_t)
  ) %>%
  select(
    model,
    Check_z,
    Check_t
  )

cat("\n")
cat("========== Type I / Coverage Consistency Check ==========\n")
print(as.data.frame(check))

# ---------------------------------------------------------
# 10) Save CSV
# ---------------------------------------------------------
out_csv <- file.path(
  OUT_DIR,
  "final_summary_type1.csv"
)

write_csv(
  summ,
  out_csv
)

cat("\n[INFO] Saved:", out_csv, "\n")

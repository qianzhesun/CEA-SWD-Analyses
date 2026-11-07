#!/usr/bin/env Rscript

# =========================================================
#  Aggregate GEE-scaled Type I error simulation results
#
#  Includes:
#    1) GEE-IND_scaled   : standardized GEE + CR3 SE
#    2) GEE-EXCH_scaled  : standardized GEE + CR3 SE
#    3) GEE-IND_naive    : standardized GEE + model-based SE
#    4) GEE-EXCH_naive   : standardized GEE + model-based SE
#
#  Null setting:
#    true INMB = 0
#
#  Metrics:
#    Used
#    EstMean
#    EmpSD
#    MeanSE_Model
#    Bias
#    RMSE
#    Coverage_z
#    CI_Width_z
#    TypeI_z
#    Coverage_t
#    CI_Width_t
#    TypeI_t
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
  "/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/nested_exchangeable/rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.5_I=16_J=5_r=0.025/TypeIError/GEE_scaled"
}

# ---------------------------------------------------------
# 2) Find all chunk files
# ---------------------------------------------------------
files <- list.files(
  OUT_DIR,
  pattern = "^chunk_task\\d+_of\\d+\\.rds$",
  full.names = TRUE
)

if (!length(files)) {
  stop("No chunk RDS files found in: ", OUT_DIR)
}

cat("[INFO] Number of chunk files found:", length(files), "\n")

# ---------------------------------------------------------
# 3) Read all chunks
# ---------------------------------------------------------
all_res <- lapply(files, readRDS)

meta0 <- all_res[[1]]$meta

inb_true <- meta0$inb_true
alpha    <- meta0$alpha

# ---------------------------------------------------------
# 4) Check null setting
# ---------------------------------------------------------
# Type I error must be evaluated under:
#
#   H0: true INMB = 0
#
# For the current setting:
#   alpha1 = 0.02
#   gamma1 = 20
#   lambda = 1000
#
#   INMB = 1000 * 0.02 - 20 = 0
# ---------------------------------------------------------

if (!is.finite(inb_true)) {
  stop("inb_true is not finite.")
}

if (abs(inb_true) > 1e-10) {
  stop(
    "This is not a null simulation. inb_true = ",
    inb_true,
    ". Type I error requires true INMB = 0."
  )
}

cat("[INFO] True INB =", inb_true, "\n")

# ---------------------------------------------------------
# 5) Combine all simulation results
# ---------------------------------------------------------
df <- do.call(
  rbind,
  lapply(all_res, function(x) x$results)
)

# In the simulation runner, ok requires both
# CR3 and naive results to be finite.
df_ok <- df %>%
  filter(ok)

# ---------------------------------------------------------
# 6) Create CR3 dataset
# ---------------------------------------------------------
df_cr3 <- df_ok %>%
  transmute(
    model = paste0(as.character(model), "_scaled"),
    
    inb = inb,
    
    se = se,
    
    ci_l = ci_l,
    ci_u = ci_u
  )

# ---------------------------------------------------------
# 7) Create naive/model-based dataset
# ---------------------------------------------------------
df_naive <- df_ok %>%
  transmute(
    model = paste0(as.character(model), "_naive"),
    
    # Same point estimator as CR3;
    # only the variance estimator differs
    inb = inb,
    
    se = se_naive,
    
    ci_l = ci_l_naive,
    ci_u = ci_u_naive
  )

# Combine CR3 + naive
df_all <- bind_rows(
  df_cr3,
  df_naive
)

# ---------------------------------------------------------
# 8) t_(I-2) reference distribution
# ---------------------------------------------------------
I <- meta0$datagen_args$n

df_t <- I - 2

tcrit <- qt(
  1 - alpha / 2,
  df = df_t
)

cat("[INFO] Number of clusters I =", I, "\n")
cat("[INFO] t degrees of freedom =", df_t, "\n")
cat("[INFO] alpha =", alpha, "\n")
cat("[INFO] t critical value =", tcrit, "\n")

# ---------------------------------------------------------
# 9) Compute final metrics
# ---------------------------------------------------------
summ <- df_all %>%
  group_by(model) %>%
  summarise(
    
    # -----------------------------------------------------
    # Number of successful simulation replicates
    # -----------------------------------------------------
    Used = sum(
      is.finite(inb) &
        is.finite(se) &
        is.finite(ci_l) &
        is.finite(ci_u)
    ),
    
    # -----------------------------------------------------
    # Point-estimator performance
    # -----------------------------------------------------
    EstMean = mean(
      inb,
      na.rm = TRUE
    ),
    
    # Empirical Monte Carlo SD of INMB estimator
    EmpSD = sd(
      inb,
      na.rm = TRUE
    ),
    
    # Average estimated SE
    MeanSE_Model = mean(
      se,
      na.rm = TRUE
    ),
    
    # -----------------------------------------------------
    # Bias
    #
    # Relative bias cannot be used because true INMB = 0.
    # -----------------------------------------------------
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
    
    # =====================================================
    # Normal / z-based inference
    # =====================================================
    
    # Coverage probability
    Coverage_z = mean(
      ci_l <= inb_true &
        inb_true <= ci_u,
      na.rm = TRUE
    ),
    
    # Mean CI width
    CI_Width_z = mean(
      ci_u - ci_l,
      na.rm = TRUE
    ),
    
    # Type I error:
    # reject H0 when 95% CI does not contain true INMB = 0
    TypeI_z = mean(
      ci_l > inb_true |
        ci_u < inb_true,
      na.rm = TRUE
    ),
    
    # =====================================================
    # t_(I-2)-based inference
    # =====================================================
    
    Coverage_t = mean(
      abs(inb - inb_true) <=
        tcrit * se,
      na.rm = TRUE
    ),
    
    CI_Width_t = mean(
      2 * tcrit * se,
      na.rm = TRUE
    ),
    
    # Type I error using t_(I-2)
    TypeI_t = mean(
      abs(inb - inb_true) >
        tcrit * se,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) %>%
  arrange(model)

# ---------------------------------------------------------
# 10) Add Monte Carlo SE for Type I error
# ---------------------------------------------------------
summ <- summ %>%
  mutate(
    
    MCSE_TypeI_z = sqrt(
      TypeI_z * (1 - TypeI_z) / Used
    ),
    
    MCSE_TypeI_t = sqrt(
      TypeI_t * (1 - TypeI_t) / Used
    )
  )

# ---------------------------------------------------------
# 11) Print summary
# ---------------------------------------------------------
cat("\n")
cat("=====================================================\n")
cat("     GEE-SCALED TYPE I ERROR SIMULATION SUMMARY      \n")
cat("=====================================================\n")

print(
  as.data.frame(summ)
)

cat("\n")
cat("True INB:", inb_true, "\n")
cat("Clusters I:", I, "\n")
cat("t df:", df_t, "\n")
cat("alpha:", alpha, "\n")

cat(
  "Original simulation rows:",
  nrow(df),
  "\n"
)

cat(
  "Used OK rows:",
  nrow(df_ok),
  "\n"
)

# ---------------------------------------------------------
# 12) Consistency check
#
# Under H0:
#
# Type I error = 1 - Coverage
#
# Therefore both differences below should be approximately 0.
# ---------------------------------------------------------
check <- summ %>%
  transmute(
    model,
    
    Check_z =
      TypeI_z -
      (1 - Coverage_z),
    
    Check_t =
      TypeI_t -
      (1 - Coverage_t)
  )

cat("\n")
cat("=====================================================\n")
cat("       TYPE I ERROR / COVERAGE CHECK                 \n")
cat("=====================================================\n")

print(
  as.data.frame(check)
)

# ---------------------------------------------------------
# 13) Save final summary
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

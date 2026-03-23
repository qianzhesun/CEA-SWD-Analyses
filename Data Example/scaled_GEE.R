#!/usr/bin/env Rscript

# =========================================================
#  REAL DATA EXAMPLE — Stepped-Wedge CEA (Bivariate)
#  Methods (ONLY):
#    1) Scaled GEE (independence)  + CR2 robust SE  -> INB, SE, 95% CI (CR2)
#    2) Scaled GEE (exchangeable)  + CR2 robust SE  -> INB, SE, 95% CI (CR2)
#
#  Scaling logic (matches simulation workflow):
#    - Build stacked long data (effect/cost) after dropping incomplete pairs
#    - Estimate marginal SDs from observed data:
#        sigma_E_hat = sd(effect), sigma_C_hat = sd(cost)
#    - Standardize stacked outcome:
#        y_std = y / sigma_label
#    - Fit GEE on y_std and compute CR2 vcov on standardized scale
#    - Transform (dE, dC) and Var/Cov back to original scale
#    - Compute INB = lambda*dE - dC and delta-method SE/CI
# =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(geepack)
  library(clubSandwich)
  library(sandwich)
})

options(contrasts = c("contr.treatment", "contr.poly"))

# --------------------------
# User parameters
# --------------------------
f <- "/gpfs/gibbs/project/li_fan/qs78/CEA-SWD-Project/Final_version/Data_Example/Haines_29088237/Standardized data/trial_data.csv"

LAMBDA <- 216
ALPHA  <- 0.05
SEED0  <- 1

DROP_INCOMPLETE_PAIRS <- TRUE

# =========================================================
# 1) Read data + map variables
# =========================================================
set.seed(SEED0)

cat("[INFO] Reading:", f, "\n")
dt <- fread(f)

stopifnot(all(c("id_cluster","site","time","trt") %in% names(dt)))
stopifnot(all(c("out_cont_1","out_cont_3") %in% names(dt)))
#stopifnot(all(c("out_cont_2","out_cont_3") %in% names(dt)))

dt <- dt %>%
  mutate(
    cluster = as.integer(id_cluster),
    site    = as.integer(site),
    time    = as.integer(time),
    arm     = as.integer(trt),
    effect  = as.numeric(out_cont_1),
    #effect  = as.numeric(out_cont_2),
    cost    = as.numeric(out_cont_3)
  )

cat("\n=== UNIQUES ===\n")
cat("clusters:", length(unique(dt$cluster)), "\n")
cat("sites:   ", length(unique(dt$site)), "\n")
cat("times:   ", length(unique(dt$time)), " range:", paste(range(dt$time), collapse=".."), "\n")
cat("arm lvls:", paste(sort(unique(dt$arm)), collapse=", "), "\n")

# =========================================================
# 2) Pair-level missingness (drop incomplete pairs)
# =========================================================
cat("\n=== MISSINGNESS (pair-level) ===\n")
dt <- dt %>% mutate(miss_pair = (!is.finite(effect)) | (!is.finite(cost)))
cat("Total rows:", nrow(dt), "\n")
cat("Rows with missing effect/cost:", sum(dt$miss_pair), "\n")

dt2 <- dt %>% mutate(patid = seq_len(n()))

if (DROP_INCOMPLETE_PAIRS) {
  dt2 <- dt2 %>% filter(is.finite(effect) & is.finite(cost))
  cat("[INFO] After dropping incomplete pairs:", nrow(dt2), "rows remain.\n")
} else {
  stop("[ERROR] This script assumes DROP_INCOMPLETE_PAIRS=TRUE.")
}

# =========================================================
# 3) Estimate marginal SDs for scaling (from observed data)
# =========================================================
sigma_E_hat <- sd(dt2$effect)
sigma_C_hat <- sd(dt2$cost)

cat("\n=== SCALE ESTIMATES (from observed data) ===\n")
cat(sprintf("sigma_E_hat = %.6f\n", sigma_E_hat))
cat(sprintf("sigma_C_hat = %.6f\n", sigma_C_hat))
if (!is.finite(sigma_E_hat) || sigma_E_hat <= 0) stop("Invalid sigma_E_hat")
if (!is.finite(sigma_C_hat) || sigma_C_hat <= 0) stop("Invalid sigma_C_hat")

# =========================================================
# 4) Build stacked long data (effect/cost)
# =========================================================
long <- bind_rows(
  dt2 %>% transmute(cluster, site, time, arm, patid,
                    label = factor("effect", levels = c("effect","cost")),
                    yL = effect),
  dt2 %>% transmute(cluster, site, time, arm, patid,
                    label = factor("cost", levels = c("effect","cost")),
                    yL = cost)
) %>%
  mutate(
    time_f = factor(time),
    obsid  = patid
  ) %>%
  arrange(obsid, label)

# Pair completeness required for a clean bivariate stacked setup
stopifnot(all(table(long$obsid) == 2L))
stopifnot(all(is.finite(long$yL)))

# =========================================================
# 5) Scaled outcome + mean model
# =========================================================
long <- long %>%
  mutate(
    scale_sd = ifelse(label == "effect", sigma_E_hat, sigma_C_hat),
    y_std    = yL / scale_sd
  )

form_fe_std <- y_std ~ label * time_f + arm * label + label:factor(site)

cat("\n=== DESIGN MATRIX RANK CHECK (SCALED) ===\n")
X <- model.matrix(form_fe_std, data = long)
cat("Rank:", qr(X)$rank, " / ", ncol(X), "\n")
if (qr(X)$rank < ncol(X)) {
  warning("Design matrix is rank-deficient (arm/time/site may be non-separable).")
}

# =========================================================
# 6) Helpers: align vcov, extract contrasts (scaled->orig), INB
# =========================================================
align_vcov_to_coef <- function(V, nm) {
  if (is.null(V)) return(NULL)
  if (is.null(dim(V)) || nrow(V) != length(nm) || ncol(V) != length(nm)) return(NULL)
  if (is.null(dimnames(V))) dimnames(V) <- list(nm, nm)
  V[nm, nm, drop = FALSE]
}

extract_treat_contrasts_scaled <- function(beta_std, V_std, names_beta,
                                           sigma_E, sigma_C) {
  arm_idx <- which(names_beta %in% c("arm"))
  int_idx <- which(names_beta %in% c("arm:label.cost", "arm:labelcost",
                                     "label.cost:arm", "labelcost:arm"))
  if (!length(arm_idx)) stop("The 'arm' main-effect was not found in coefficients.")
  
  # effect treat effect (std scale): beta_arm
  L_eff  <- rep(0, length(beta_std)); L_eff[arm_idx] <- 1
  
  # cost treat effect (std scale): beta_arm + beta_arm:label.cost (if present)
  L_cost <- rep(0, length(beta_std)); L_cost[arm_idx] <- 1
  if (length(int_idx)) L_cost[int_idx] <- 1
  
  b_eff_std  <- as.numeric(crossprod(L_eff,  beta_std))
  b_cost_std <- as.numeric(crossprod(L_cost, beta_std))
  
  var_eff_std  <- as.numeric(t(L_eff ) %*% V_std %*% L_eff )
  var_cost_std <- as.numeric(t(L_cost) %*% V_std %*% L_cost)
  cov_ce_std   <- as.numeric(t(L_cost) %*% V_std %*% L_eff )
  
  # Back to original scale
  b_eff  <- sigma_E * b_eff_std
  b_cost <- sigma_C * b_cost_std
  
  var_eff  <- (sigma_E^2) * var_eff_std
  var_cost <- (sigma_C^2) * var_cost_std
  cov_ce   <- (sigma_C * sigma_E) * cov_ce_std
  
  list(dE = b_eff, dC = b_cost, b_cost = b_cost, b_eff = b_eff,
       var_cost = var_cost, var_eff = var_eff, cov_ce = cov_ce)
}


to_inb <- function(ext, lambda, alpha = 0.05) {
  if (is.null(ext)) {
    return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  }
  
  # ext$b_eff is raw LOS effect on original scale
  dE <- -ext$b_eff
  dC <-  ext$b_cost
  
  varE  <- ext$var_eff
  varC  <- ext$var_cost
  covCE <- -ext$cov_ce   # Cov(C, -LOS) = -Cov(C, LOS)
  
  inb <- lambda * dE - dC
  se  <- sqrt(pmax(lambda^2 * varE + varC - 2 * lambda * covCE, 0))
  
  z <- qnorm(1 - alpha/2)
  c(inb = inb, se = se, ci_l = inb - z * se, ci_u = inb + z * se)
}

fit_scaled_gee_cr2 <- function(df_long_scaled, corstr = c("independence","exchangeable"),
                               sigma_E, sigma_C) {
  corstr <- match.arg(corstr)
  
  gee <- tryCatch(
    geeglm(form_fe_std, id = cluster, data = df_long_scaled,
           family = gaussian(), corstr = corstr),
    error = function(e) {
      cat("[ERROR] geeglm failed:", conditionMessage(e), "\n")
      NULL
    }
  )
  if (is.null(gee)) return(NULL)
  
  cat("\n--- geepack::summary() [SCALED] (NOTE: SE here is NOT CR2) ---\n")
  print(summary(gee))
  
  V_std <- tryCatch(
    vcovCR(gee, cluster = df_long_scaled$cluster, type = "CR2"),
    error = function(e) {
      cat("[WARN] vcovCR failed, fallback vcovCL:", conditionMessage(e), "\n")
      tryCatch(vcovCL(gee, cluster = df_long_scaled$cluster), error = function(e2) NULL)
    }
  )
  if (is.null(V_std)) return(NULL)
  
  beta_std <- coef(gee)
  nm <- names(beta_std)
  V_std <- align_vcov_to_coef(V_std, nm)
  if (is.null(V_std)) return(NULL)
  
  # Optional: print CR2 SE for key treatment terms (standardized scale)
  se_cr2 <- sqrt(diag(V_std))
  key <- intersect(names(se_cr2), c("arm","arm:labelcost","arm:label.cost","labelcost:arm","label.cost:arm"))
  cat("\n--- CR2 SE on standardized scale: key coefficients ---\n")
  if (length(key)) print(se_cr2[key]) else cat("(no key terms matched)\n")
  
  extract_treat_contrasts_scaled(beta_std, V_std, nm, sigma_E, sigma_C)
}

# =========================================================
# 7) Run only the two requested models + summary
# =========================================================
cat("\n=== FIT: Scaled GEE (independence) + CR2 ===\n")
ext_ind <- fit_scaled_gee_cr2(long, corstr = "independence",
                              sigma_E = sigma_E_hat, sigma_C = sigma_C_hat)
cat(sprintf("[GEE_ind_CR2_scaled] dLOS (raw LOS effect, original scale) = %.6f\n", ext_ind$dE))
cat(sprintf("[GEE_ind_CR2_scaled] dC   (cost effect, original scale)    = %.6f\n", ext_ind$dC))
cat(sprintf("[GEE_ind_CR2_scaled] dE   (health gain = -dLOS)            = %.6f\n", -ext_ind$dE))
res_ind <- to_inb(ext_ind, LAMBDA, ALPHA)
print(res_ind)

cat("\n=== FIT: Scaled GEE (exchangeable) + CR2 ===\n")
ext_exc <- fit_scaled_gee_cr2(long, corstr = "exchangeable",
                              sigma_E = sigma_E_hat, sigma_C = sigma_C_hat)
cat(sprintf("[GEE_exch_CR2_scaled] dLOS (raw LOS effect, original scale) = %.6f\n", ext_exc$dE))
cat(sprintf("[GEE_exch_CR2_scaled] dC   (cost effect, original scale)    = %.6f\n", ext_exc$dC))
cat(sprintf("[GEE_exch_CR2_scaled] dE   (health gain = -dLOS)            = %.6f\n", -ext_exc$dE))
res_exc <- to_inb(ext_exc, LAMBDA, ALPHA)
print(res_exc)

cat("\n=== SUMMARY TABLE (CR2-based) ===\n")
out_tab <- rbind(
  data.frame(model = "GEE_ind_CR2_scaled",  t(res_ind)),
  data.frame(model = "GEE_exch_CR2_scaled", t(res_exc))
)
print(out_tab)

cat("\nDONE.\n")


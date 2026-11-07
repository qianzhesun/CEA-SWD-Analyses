#!/usr/bin/env Rscript

# =========================================================
# REAL DATA EXAMPLE — Stepped-Wedge Cost-Effectiveness Analysis
# Bivariate effect/cost analysis: 8 methods
#
# Order:
#   GEE
#     1) GEE-IND
#     2) GEE-EXCH
#     3) GEE-IND-scaled
#     4) GEE-EXCH-scaled
#   EM
#     5) EM-EXCH : simple exchangeable, cluster random intercept
#     6) EM-NE   : nested exchangeable, cluster + cluster-period random intercepts
#   TSB
#     7) TSB
#     8) TSB-PP
#
# Common analysis choices:
#   - Same input data for all 8 methods
#   - effect = out_cont_1 (raw LOS)
#   - cost   = out_cont_3
#   - Drop the same incomplete effect/cost pairs before ANY model is fitted
#   - Adjust for period and site
#   - dE = -dLOS (smaller LOS is a health gain)
#   - INB = lambda * dE - dC
#   - Final dLOS/dE/dC/INB are all reported on ORIGINAL units
#
# Scaling:
#   - Scaled GEE: divide each outcome by its observed marginal SD, fit,
#                 then transform effects and covariance back to original units.
#   - EM methods: cost is divided by COST_SCALE only for numerical stability,
#                 then transformed back to original cost units.
# =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(geepack)
  library(clubSandwich)
  library(sandwich)
  library(nlme)
  library(lme4)
  library(Matrix)
  library(numDeriv)
  if (!requireNamespace("scmSpillover", quietly = TRUE)) {
    stop("Package 'scmSpillover' not installed. Please install it before running.")
  }
  library(scmSpillover)
})

options(contrasts = c("contr.treatment", "contr.poly"))

# =========================================================
# 0) User settings
# =========================================================
f <- "/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/data_example/Haines_29088237/Standardized_data/trial_data.csv"

LAMBDA <- 216
ALPHA  <- 0.05
SEED0  <- 1

R_BOOT_TSB <- 200

MAXITER_EM <- 500
EPSILON_EM <- 1e-4
COST_SCALE <- 1000

DROP_INCOMPLETE_PAIRS <- TRUE

# =========================================================
# 1) Read data ONCE + common variable mapping
# =========================================================
set.seed(SEED0)
cat("[INFO] Reading:", f, "\n")
dt_raw <- fread(f)

stopifnot(all(c("id_cluster", "site", "time", "trt") %in% names(dt_raw)))
stopifnot(all(c("out_cont_1", "out_cont_3") %in% names(dt_raw)))

dt <- dt_raw %>%
  transmute(
    cluster = as.integer(id_cluster),
    site    = as.integer(site),
    time    = as.integer(time),
    arm     = as.integer(trt),
    effect  = as.numeric(out_cont_1),
    cost    = as.numeric(out_cont_3)
  )

cat("\n=== UNIQUES BEFORE COMPLETE-PAIR FILTER ===\n")
cat("rows:     ", nrow(dt), "\n")
cat("clusters: ", length(unique(dt$cluster)), "\n")
cat("sites:    ", length(unique(dt$site)), "\n")
cat("times:    ", length(unique(dt$time)), " range: ", paste(range(dt$time), collapse = ".."), "\n", sep = "")
cat("arm lvls: ", paste(sort(unique(dt$arm)), collapse = ", "), "\n", sep = "")

cat("\n=== CHECK: site vs cluster mapping ===\n")
cat("Sites per cluster (should be 1 always):\n")
print(summary(dt %>% distinct(cluster, site) %>% count(cluster) %>% pull(n)))
cat("Clusters per site:\n")
print(summary(dt %>% distinct(site, cluster) %>% count(site) %>% pull(n)))

# =========================================================
# 2) ONE common complete-pair filter for ALL 8 methods
# =========================================================
dt <- dt %>%
  mutate(miss_pair = (!is.finite(effect)) | (!is.finite(cost)))

cat("\n=== MISSINGNESS (pair-level) ===\n")
cat("Total rows:", nrow(dt), "\n")
cat("Rows with missing effect/cost:", sum(dt$miss_pair), "\n")

if (!DROP_INCOMPLETE_PAIRS) {
  stop("This integrated script assumes DROP_INCOMPLETE_PAIRS=TRUE.")
}

dt <- dt %>%
  filter(!miss_pair) %>%
  select(-miss_pair) %>%
  mutate(patid = seq_len(n()))

cat("[INFO] Common analysis sample after dropping incomplete pairs:", nrow(dt), "rows.\n")

# =========================================================
# 3) Build common stacked long data for GEE + TSB
# =========================================================
long <- bind_rows(
  dt %>% transmute(cluster, site, time, arm, patid,
                   label = factor("effect", levels = c("effect", "cost")),
                   yL = effect),
  dt %>% transmute(cluster, site, time, arm, patid,
                   label = factor("cost", levels = c("effect", "cost")),
                   yL = cost)
) %>%
  mutate(
    time_f = factor(time),
    obsid  = patid
  ) %>%
  arrange(obsid, label)

stopifnot(all(table(long$obsid) == 2L))
stopifnot(all(is.finite(long$yL)))

# Outcome-specific time, treatment, and site effects.
form_fe <- yL ~ label * time_f + arm * label + label:factor(site)

cat("\n=== DESIGN MATRIX RANK CHECK: UNSCALED GEE/TSB ===\n")
X_unscaled <- model.matrix(form_fe, data = long)
cat("Rank:", qr(X_unscaled)$rank, "/", ncol(X_unscaled), "\n")
if (qr(X_unscaled)$rank < ncol(X_unscaled)) {
  warning("Unscaled design matrix is rank-deficient.")
}

# =========================================================
# 4) Prepare scaled GEE data from the SAME common sample
# =========================================================
sigma_E_hat <- sd(dt$effect)
sigma_C_hat <- sd(dt$cost)
if (!is.finite(sigma_E_hat) || sigma_E_hat <= 0) stop("Invalid sigma_E_hat")
if (!is.finite(sigma_C_hat) || sigma_C_hat <= 0) stop("Invalid sigma_C_hat")

cat("\n=== SCALE ESTIMATES FOR SCALED GEE ===\n")
cat(sprintf("sigma_E_hat = %.6f\n", sigma_E_hat))
cat(sprintf("sigma_C_hat = %.6f\n", sigma_C_hat))

long_scaled <- long %>%
  mutate(
    scale_sd = ifelse(label == "effect", sigma_E_hat, sigma_C_hat),
    y_std = yL / scale_sd
  )

form_fe_std <- y_std ~ label * time_f + arm * label + label:factor(site)

cat("\n=== DESIGN MATRIX RANK CHECK: SCALED GEE ===\n")
X_scaled <- model.matrix(form_fe_std, data = long_scaled)
cat("Rank:", qr(X_scaled)$rank, "/", ncol(X_scaled), "\n")
if (qr(X_scaled)$rank < ncol(X_scaled)) {
  warning("Scaled design matrix is rank-deficient.")
}

# =========================================================
# 5) Prepare EM data from the SAME common sample
# =========================================================
dt_em <- dt %>%
  transmute(
    cluster = factor(cluster),
    site    = factor(site),
    time    = factor(time),
    arm     = as.numeric(arm),
    out1    = as.numeric(effect),
    out2    = as.numeric(cost),
    out2_scaled = as.numeric(cost) / COST_SCALE
  )


# =========================================================
# 6) GEE helpers: unscaled + scaled
# =========================================================
extract_treat_contrasts <- function(beta, V, names_beta) {
  arm_idx <- which(names_beta %in% c("arm"))
  int_idx <- which(names_beta %in% c("arm:labelcost", "arm:label.cost",
                                     "labelcost:arm", "label.cost:arm"))
  if (!length(arm_idx)) stop("The 'arm' main-effect (treatment effect for effect outcome) not found.")
  
  L_eff <- rep(0, length(beta)); L_eff[arm_idx] <- 1
  
  L_cost <- rep(0, length(beta)); L_cost[arm_idx] <- 1
  if (length(int_idx)) L_cost[int_idx] <- 1
  
  b_cost   <- as.numeric(crossprod(L_cost, beta))
  b_eff    <- as.numeric(crossprod(L_eff,  beta))   # raw LOS effect
  var_cost <- as.numeric(t(L_cost) %*% V %*% L_cost)
  var_eff  <- as.numeric(t(L_eff ) %*% V %*% L_eff )
  cov_ce   <- as.numeric(t(L_cost) %*% V %*% L_eff )
  
  list(
    dE       = b_eff,     # this is raw LOS effect
    dC       = b_cost,
    b_eff    = b_eff,
    b_cost   = b_cost,
    var_eff  = var_eff,
    var_cost = var_cost,
    cov_ce   = cov_ce
  )
}



to_inb <- function(ext, lambda, alpha = 0.05) {
  if (is.null(ext)) {
    return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  }
  
  # Model outputs are on raw LOS scale:
  #   d_los   = ext$b_eff
  #   d_c     = ext$b_cost
  # Standard INB defines health gain as:
  #   dE = - d_los
  dE <- -ext$b_eff
  dC <-  ext$b_cost
  
  varE  <- ext$var_eff                 # Var(-d_los) = Var(d_los)
  varC  <- ext$var_cost
  covCE <- -ext$cov_ce                 # Cov(dC, -d_los) = -Cov(dC, d_los)
  
  inb <- lambda * dE - dC
  se  <- sqrt(pmax(lambda^2 * varE + varC - 2 * lambda * covCE, 0))
  
  z <- qnorm(1 - alpha/2)
  c(inb = inb, se = se, ci_l = inb - z * se, ci_u = inb + z * se)
}

# =========================================================
# 7) GEE fits (CR3 robust inference)
#    We ALSO print geepack::summary() for debugging / diagnostics.
# =========================================================
fit_gee_ind_cr3 <- function(df_long, form_fe) {
  
  gee <- tryCatch(
    geeglm(form_fe, id = cluster, data = df_long,
           family = gaussian(), corstr = "independence"),
    error = function(e) NULL
  )
  if (is.null(gee)) return(NULL)
  
  cat("\n--- geepack::summary() (NOTE: SE here is NOT CR3) ---\n")
  print(summary(gee))
  
  V <- tryCatch(
    vcovCR(gee, cluster = df_long$cluster, type = "CR3"),
    error = function(e) NULL
    #error = function(e) tryCatch(vcovCL(gee, cluster = df_long$cluster),
    #                             error = function(e2) NULL)
  )
  if (is.null(V)) return(NULL)
  
  # Print CR3 SE for key treatment coefficients, if present
  se_cr3 <- sqrt(diag(V))
  nm <- names(coef(gee))
  cat("\n--- CR3 SE (used for inference): key coefficients ---\n")
  key <- intersect(names(se_cr3), c("arm","arm:labelcost","arm:label.cost","labelcost:arm","label.cost:arm"))
  if (length(key)) print(se_cr3[key])
  
  beta <- coef(gee); nm <- names(beta)
  extract_treat_contrasts(beta, V, nm)
}

fit_gee_exch_cr3 <- function(df_long, form_fe) {
  
  gee <- tryCatch(
    geeglm(form_fe, id = cluster, data = df_long,
           family = gaussian(), corstr = "exchangeable"),
    error = function(e) NULL
  )
  if (is.null(gee)) return(NULL)
  
  cat("\n--- geepack::summary() (NOTE: SE here is NOT CR3) ---\n")
  print(summary(gee))
  
  V <- tryCatch(
    vcovCR(gee, cluster = df_long$cluster, type = "CR3"),
    error = function(e) NULL
    #error = function(e) tryCatch(vcovCL(gee, cluster = df_long$cluster),
    #                             error = function(e2) NULL)
  )
  if (is.null(V)) return(NULL)
  
  se_cr3 <- sqrt(diag(V))
  cat("\n--- CR3 SE (used for inference): key coefficients ---\n")
  key <- intersect(names(se_cr3), c("arm","arm:labelcost","arm:label.cost","labelcost:arm","label.cost:arm"))
  if (length(key)) print(se_cr3[key])
  
  beta <- coef(gee); nm <- names(beta)
  extract_treat_contrasts(beta, V, nm)
}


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

fit_scaled_gee_cr3 <- function(df_long_scaled, corstr = c("independence","exchangeable"),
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
  
  cat("\n--- geepack::summary() [SCALED] (NOTE: SE here is NOT CR3) ---\n")
  print(summary(gee))
  
  V_std <- tryCatch(
    vcovCR(gee, cluster = df_long_scaled$cluster, type = "CR3"),
    error = function(e) {
      cat("[ERROR] CR3 vcovCR failed:", conditionMessage(e), "\n")
      NULL
    }
  )
  if (is.null(V_std)) return(NULL)
  
  beta_std <- coef(gee)
  nm <- names(beta_std)
  V_std <- align_vcov_to_coef(V_std, nm)
  if (is.null(V_std)) return(NULL)
  
  # Optional: print CR3 SE for key treatment terms (standardized scale)
  se_cr3 <- sqrt(diag(V_std))
  key <- intersect(names(se_cr3), c("arm","arm:labelcost","arm:label.cost","labelcost:arm","label.cost:arm"))
  cat("\n--- CR3 SE on standardized scale: key coefficients ---\n")
  if (length(key)) print(se_cr3[key]) else cat("(no key terms matched)\n")
  
  extract_treat_contrasts_scaled(beta_std, V_std, nm, sigma_E, sigma_C)
}

# =========================================================
# 7) EM-EXCH helpers
# =========================================================
EM.estim_EXCH <- function(data, formula1, formula2,
                          maxiter = 500, epsilon = 1e-4,
                          verbose = FALSE,
                          tol_pd = 1e-8,
                          ridge = 1e-8) {
  
  # *** CRITICAL: avoid data.table subsetting semantics ***
  data <- as.data.frame(data)
  
  make_pd <- function(S, tol = 1e-8,
                      keepDiag = TRUE,
                      corr = FALSE,
                      conv.tol = 1e-7) {
    # Higham nearest PD projection via Matrix::nearPD
    as.matrix(Matrix::nearPD(
      S,
      corr = corr,
      keepDiag = keepDiag,
      ensureSymmetry = TRUE,
      posd.tol = tol,
      conv.tol = conv.tol
    )$mat)
  }
  
  chol_inv <- function(S) {
    S_pd <- make_pd(S, tol = tol_pd, keepDiag = TRUE, corr = FALSE)
    chol2inv(chol(S_pd))
  }
  
  chol_logdet <- function(S) {
    S_pd <- make_pd(S, tol = tol_pd, keepDiag = TRUE, corr = FALSE)
    R <- chol(S_pd)
    2 * sum(log(diag(R)))
  }
  
  fm1 <- tryCatch(nlme::lme(formula1, random = ~1 | cluster, data = data),
                  error = function(e) e)
  fm2 <- tryCatch(nlme::lme(formula2, random = ~1 | cluster, data = data),
                  error = function(e) e)
  
  if (inherits(fm1, "error") || inherits(fm2, "error")) {
    cat("\n[EM INIT ERROR] lme failed.\n")
    if (inherits(fm1, "error")) cat("fm1 error:", conditionMessage(fm1), "\n")
    if (inherits(fm2, "error")) cat("fm2 error:", conditionMessage(fm2), "\n")
    return(list(ok = FALSE, SEcheck = "INIT_LME_FAIL"))
  }
  
  X <- model.matrix(formula1, data = data)
  X_names <- colnames(X)
  p <- ncol(X)
  
  zeta <- c(as.numeric(nlme::fixef(fm1)), as.numeric(nlme::fixef(fm2)))
  if (length(zeta) != 2 * p) {
    return(list(ok = FALSE, SEcheck = "INIT_ZETA_LEN_MISMATCH", X_names = X_names))
  }
  
  beta1 <- zeta[1:p]
  beta2 <- zeta[(p + 1):(2 * p)]
  
  out1_name <- all.vars(formula1)[1]
  out2_name <- all.vars(formula2)[1]
  
  # safe column extraction
  Y <- as.matrix(data[, c(out1_name, out2_name), drop = FALSE])
  
  stopifnot(nrow(X) == nrow(data))
  stopifnot(nrow(Y) == nrow(data))
  
  ID <- as.integer(data$cluster)     # per-row cluster id
  stopifnot(length(ID) == nrow(data))
  
  m <- as.integer(table(ID))
  n <- length(m)
  
  ESSphi1 <- matrix(0, n, 2)
  ESSphi2 <- array(0, c(2, 2, n))
  
  floorv <- 1e-6
  s2phi1 <- as.numeric(nlme::VarCorr(fm1)[1, 1]); s2phi1 <- ifelse(!is.finite(s2phi1) || s2phi1 <= 0, floorv, s2phi1)
  s2phi2 <- as.numeric(nlme::VarCorr(fm2)[1, 1]); s2phi2 <- ifelse(!is.finite(s2phi2) || s2phi2 <= 0, floorv, s2phi2)
  s2e1   <- as.numeric(nlme::VarCorr(fm1)[2, 1]); s2e1   <- ifelse(!is.finite(s2e1)   || s2e1   <= 0, floorv, s2e1)
  s2e2   <- as.numeric(nlme::VarCorr(fm2)[2, 1]); s2e2   <- ifelse(!is.finite(s2e2)   || s2e2   <= 0, floorv, s2e2)
  
  SigmaPhi <- make_pd(diag(c(s2phi1, s2phi2)))
  SigmaE   <- make_pd(diag(c(s2e1, s2e2)))
  
  InvS2Phi <- chol_inv(SigmaPhi)
  InvS2E   <- chol_inv(SigmaE)
  
  loglik <- function(theta) {
    beta1 <- theta[1:p]
    beta2 <- theta[(p + 1):(2 * p)]
    idx   <- 2 * p
    
    SigmaPhi_loc <- matrix(theta[(idx + 1):(idx + 4)], 2, 2, byrow = TRUE)
    SigmaE_loc   <- matrix(theta[(idx + 5):(idx + 8)], 2, 2, byrow = TRUE)
    
    SigmaPhi_loc <- make_pd(SigmaPhi_loc)
    SigmaE_loc   <- make_pd(SigmaE_loc)
    InvS2E_loc   <- chol_inv(SigmaE_loc)
    
    ll <- 0
    for (j in 1:n) {
      sel <- (ID == j)
      Yj <- Y[sel, , drop = FALSE]
      Xj <- X[sel, , drop = FALSE]
      mj <- m[j]
      
      residj <- Yj - cbind(Xj %*% beta1, Xj %*% beta2)
      obs <- c(t(residj))
      
      Vj <- SigmaE_loc + mj * SigmaPhi_loc
      
      ldE  <- chol_logdet(SigmaE_loc)
      ldVj <- chol_logdet(Vj)
      
      InvVj <- chol_inv(Vj)
      InvSS <- InvVj - InvS2E_loc
      
      Invj <- kronecker(diag(mj), InvS2E_loc) +
        kronecker(matrix(1, mj, mj), InvSS) / mj
      
      quad <- as.numeric(t(obs) %*% Invj %*% obs)
      ll <- ll - 0.5 * ((mj - 1) * ldE + ldVj + quad)
    }
    ll
  }
  
  theta <- c(zeta, c(t(SigmaPhi)), c(t(SigmaE)))
  LLold <- tryCatch(loglik(theta), error = function(e) e)
  if (inherits(LLold, "error") || !is.finite(LLold)) {
    cat("\n[LL_INIT_FAIL DETAILS]\n")
    if (inherits(LLold, "error")) cat("loglik error:", conditionMessage(LLold), "\n")
    return(list(ok = FALSE, SEcheck = "LL_INIT_FAIL", X_names = X_names))
  }
  
  delta <- 2 * epsilon
  iter  <- 1
  ok_em <- TRUE
  
  while (iter <= maxiter && delta > epsilon) {
    
    for (j in 1:n) {
      sel <- (ID == j)
      Yj <- Y[sel, , drop = FALSE]
      Xj <- X[sel, , drop = FALSE]
      mj <- m[j]
      
      residj <- Yj - cbind(Xj %*% beta1, Xj %*% beta2)
      
      Vj <- tryCatch(chol_inv(InvS2Phi + mj * InvS2E), error = function(e) NULL)
      if (is.null(Vj) || any(!is.finite(Vj))) { ok_em <- FALSE; break }
      
      Muj <- as.numeric(Vj %*% InvS2E %*% colSums(residj))
      ESSphi1[j, ] <- Muj
      ESSphi2[, , j] <- Vj + tcrossprod(Muj)
    }
    if (!ok_em) break
    
    SigmaPhi <- apply(ESSphi2, 1:2, sum) / n
    SigmaPhi <- make_pd(SigmaPhi)
    InvS2Phi <- chol_inv(SigmaPhi)
    
    XXt <- crossprod(X)
    Vzeta <- tryCatch(solve(kronecker(InvS2E, XXt)), error = function(e) NULL)
    if (is.null(Vzeta) || any(!is.finite(Vzeta))) { ok_em <- FALSE; break }
    
    rz1 <- t(X) %*% (Y[, 1] - ESSphi1[ID, 1])
    rz2 <- t(X) %*% (Y[, 2] - ESSphi1[ID, 2])
    
    zeta <- as.numeric(
      Vzeta %*% rbind(
        InvS2E[1, 1] * rz1 + InvS2E[1, 2] * rz2,
        InvS2E[2, 1] * rz1 + InvS2E[2, 2] * rz2
      )
    )
    
    beta1 <- zeta[1:p]
    beta2 <- zeta[(p + 1):(2 * p)]
    
    re <- Y - cbind(X %*% beta1, X %*% beta2)
    rss <- crossprod(re) +
      rowSums(sweep(ESSphi2, 3, m, "*"), dims = 2) -
      crossprod(ESSphi1, rowsum(re, ID)) -
      crossprod(rowsum(re, ID), ESSphi1)
    
    SigmaE <- rss / sum(m)
    SigmaE <- make_pd(SigmaE)
    InvS2E <- chol_inv(SigmaE)
    
    theta <- c(zeta, c(t(SigmaPhi)), c(t(SigmaE)))
    LLnew <- tryCatch(loglik(theta), error = function(e) NA_real_)
    if (!is.finite(LLnew)) { ok_em <- FALSE; break }
    
    delta <- abs(LLnew - LLold)
    LLold <- LLnew
    if (verbose) cat("iter =", iter, "logLik =", LLnew, "delta =", delta, "\n")
    iter <- iter + 1
  }
  
  thetah_final <- c(zeta, c(t(SigmaPhi)), c(t(SigmaE)))
  Vtheta <- matrix(NA_real_, length(thetah_final), length(thetah_final))
  SEcheck <- if (ok_em) "SKIPPED" else "EM_FAIL"
  
  if (ok_em) {
    H <- try(numDeriv::hessian(loglik, thetah_final), silent = TRUE)
    if (!inherits(H, "try-error") && all(is.finite(H))) {
      G <- try(solve(-H), silent = TRUE)
      if (!inherits(G, "try-error") && all(is.finite(G))) {
        Vtheta <- G
        SEcheck <- if (all(is.finite(diag(Vtheta))) && min(diag(Vtheta)) > 0) "GOOD" else "WARN"
      } else SEcheck <- "INVERT_FAIL"
    } else SEcheck <- "HESSIAN_FAIL"
  }
  
  list(
    ok = isTRUE(ok_em),
    theta = list(zeta = zeta, SigmaE = SigmaE, SigmaPhi = SigmaPhi),
    loglik = LLold,
    iter = iter,
    Vtheta = Vtheta,
    X_names = X_names,
    SEcheck = SEcheck
  )
}

fit_em_exch_real <- function(dat, lambda = 1000, alpha = 0.05,
                             maxiter = 500, epsilon = 1e-4,
                             cost_scale = 1000) {
  
  # IMPORTANT: no factor() wrapping since dt$time and dt$site are already factors
  form1 <- out1        ~ arm + time + site
  form2 <- out2_scaled ~ arm + time + site
  
  em <- EM.estim_EXCH(dat, form1, form2, maxiter = maxiter, epsilon = epsilon, verbose = FALSE)
  
  if (is.null(em) || !isTRUE(em$ok) || is.null(em$theta$zeta) || any(!is.finite(em$theta$zeta))) {
    return(list(ok = FALSE, msg = "EM failed",
                dLOS = NA_real_, dE = NA_real_, dC = NA_real_,
                inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
                em = em))
  }
  
  X_names <- em$X_names
  p <- length(X_names)
  
  arm_idx <- which(X_names == "arm")
  if (length(arm_idx) != 1L) {
    return(list(ok = FALSE, msg = "arm coefficient not found uniquely",
                dLOS = NA_real_, dE = NA_real_, dC = NA_real_,
                inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
                em = em))
  }
  
  zeta <- as.numeric(em$theta$zeta)
  beta1 <- zeta[1:p]
  beta2 <- zeta[(p + 1):(2 * p)]
  
  dLOS <- as.numeric(beta1[arm_idx])
  dC_scaled <- as.numeric(beta2[arm_idx])
  dC <- dC_scaled * cost_scale
  
  dE <- -dLOS
  inb <- lambda * dE - dC
  
  Vtheta <- em$Vtheta
  if (is.null(Vtheta) || any(!is.finite(Vtheta)) || any(dim(Vtheta) < 2 * p)) {
    return(list(ok = TRUE, msg = "No valid Vtheta; INB SE unavailable",
                dLOS = dLOS, dE = dE, dC = dC, inb = inb,
                se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
                em = em))
  }
  
  idx1 <- 1:p
  idx2 <- (p + 1):(2 * p)
  
  V11 <- Vtheta[idx1, idx1, drop = FALSE]
  V22 <- Vtheta[idx2, idx2, drop = FALSE]
  V12 <- Vtheta[idx1, idx2, drop = FALSE]
  
  dLOS <- as.numeric(beta1[arm_idx])
  dC_scaled <- as.numeric(beta2[arm_idx])
  dC <- dC_scaled * cost_scale
  
  dE <- -dLOS
  
  vLOS <- as.numeric(V11[arm_idx, arm_idx])
  vC_scaled <- as.numeric(V22[arm_idx, arm_idx])
  cLOS_C_scaled <- as.numeric(V12[arm_idx, arm_idx])
  
  vC <- vC_scaled * cost_scale^2
  cLOS_C <- cLOS_C_scaled * cost_scale
  
  vE <- vLOS
  cEC <- -cLOS_C
  
  var_inb <- lambda^2 * vE + vC - 2 * lambda * cEC
  
  se <- sqrt(pmax(var_inb, 0))
  z <- qnorm(1 - alpha / 2)
  
  list(ok = TRUE, msg = "OK",
       dLOS = dLOS, dE = dE, dC = dC,
       inb = inb, se = se,
       ci_l = inb - z * se,
       ci_u = inb + z * se,
       em = em)
}


# =========================================================
# 4) ICC / rho extractor for SIMPLE exchangeable
#    From EM-EXCH outputs: SigmaPhi (cluster RE), SigmaE (residual)
# =========================================================
calc_rho_simple_exchangeable <- function(SigmaPhi, SigmaE, cost_scale = 1) {
  stopifnot(is.matrix(SigmaPhi), is.matrix(SigmaE),
            all(dim(SigmaPhi) == c(2,2)), all(dim(SigmaE) == c(2,2)))
  
  # If cost was scaled in the model (out2_scaled = out2 / cost_scale),
  # then Sigma entries involving cost are on the SCALED unit.
  # Convert SigmaPhi and SigmaE back to ORIGINAL cost units before computing rhos.
  #
  # Mapping for any 2x2 covariance matrix S:
  #   Var(E) unchanged
  #   Var(C) *= cost_scale^2
  #   Cov(E,C) *= cost_scale
  unscale_cov2 <- function(S, s) {
    S2 <- S
    S2[2,2] <- S2[2,2] * s^2
    S2[1,2] <- S2[1,2] * s
    S2[2,1] <- S2[2,1] * s
    S2
  }
  
  SigmaPhi_u <- unscale_cov2(SigmaPhi, cost_scale)
  SigmaE_u   <- unscale_cov2(SigmaE,   cost_scale)
  
  # total (marginal) covariance
  SigmaTot <- SigmaPhi_u + SigmaE_u
  
  # rho0^E, rho0^C: ICCs (cluster variance / total variance)
  rho0_E <- as.numeric(SigmaPhi_u[1,1] / SigmaTot[1,1])
  rho0_C <- as.numeric(SigmaPhi_u[2,2] / SigmaTot[2,2])
  
  # rho0^{EC}: cluster-level cross-cov standardized by marginal SDs
  rho0_EC <- as.numeric(SigmaPhi_u[1,2] / sqrt(SigmaTot[1,1] * SigmaTot[2,2]))
  
  # rho2^{EC}: within-individual (residual) correlation between effect & cost
  rho2_EC <- as.numeric(SigmaE_u[1,2] / sqrt(SigmaE_u[1,1] * SigmaE_u[2,2]))
  
  c(rho0_E = rho0_E,
    rho0_C = rho0_C,
    rho0_EC = rho0_EC,
    rho2_EC = rho2_EC)
}

# =========================================================
# 8) EM-NE helpers
# =========================================================
bdiag_m <- function(lmat) {
  if (!length(lmat)) return(new("dgCMatrix"))
  stopifnot(is.list(lmat), is.matrix(lmat[[1]]))
  k <- nrow(lmat[[1]])
  stopifnot(k == ncol(lmat[[1]]))
  stopifnot(all(vapply(lmat, function(A) all(dim(A) == c(k, k)), logical(1))))
  N <- length(lmat)
  M <- as.integer(N * k)
  new("dgCMatrix",
      Dim = c(M, M),
      i = as.vector(matrix(0L:(M - 1L), nrow = k)[, rep(seq_len(N), each = k)]),
      p = k * 0L:M,
      x = as.double(unlist(lmat, recursive = FALSE, use.names = FALSE)))
}

# ---- helper: stable log(det(.)) ----
logdet2 <- function(S) {
  S <- as.matrix(S)
  as.numeric(determinant(S, logarithm = TRUE)$modulus)
}

EM.estim_NE <- function(data, fm1, fm2, cluster, cluster.period,
                                maxiter = 500, epsilon = 1e-4, verbose = FALSE) {
  
  K <- 2L
  
  # -------------------------
  # Fixed effects / design
  # -------------------------
  beta1 <- as.numeric(lme4::fixef(fm1))
  beta2 <- as.numeric(lme4::fixef(fm2))
  if (length(beta1) != length(beta2)) stop("fm1 and fm2 must have same FE length.")
  nvar <- length(beta1)
  
  X <- lme4::getME(fm1, "X")
  colnames(X) <- names(lme4::fixef(fm1))
  
  Y <- cbind(model.response(model.frame(fm1)),
             model.response(model.frame(fm2)))
  
  if (nrow(X) != nrow(Y)) stop("X and Y row counts mismatch.")
  if (nrow(X) != nrow(data)) stop("data rows must match model frame rows. Fit fm1/fm2 on the same data.")
  
  # -------------------------
  # IDs (global factor-level ordering matters)
  # -------------------------
  clust_raw <- data[, paste(cluster)]
  cp_raw    <- data[, paste(cluster.period)]
  
  # cluster -> 1:n
  u_clust <- sort(unique(clust_raw))
  n <- length(u_clust)
  ID <- match(clust_raw, u_clust)
  
  # cluster-period -> 1:np, ordered by (cluster, cp)
  cp_info <- unique(data.frame(clust = clust_raw, cp = cp_raw,
                               stringsAsFactors = FALSE))
  cp_info$clust_id <- match(cp_info$clust, u_clust)
  cp_info <- cp_info[order(cp_info$clust_id, cp_info$cp), ]
  np <- nrow(cp_info)
  cp_info$cpid <- 1:np
  
  cp_lookup <- setNames(cp_info$cpid, as.character(cp_info$cp))
  IDp <- as.integer(cp_lookup[as.character(cp_raw)])
  
  m  <- as.integer(table(ID))     # cluster sizes
  mp <- as.integer(table(IDp))    # cluster-period sizes
  
  if (sum(m)  != nrow(X)) stop("sum(m) != nrow(X)")
  if (sum(mp) != nrow(X)) stop("sum(mp) != nrow(X)")
  
  X_by_cluster <- split(seq_len(nrow(X)), ID)
  
  # number of observed periods in each cluster
  nperiods <- as.integer(table(cp_info$clust_id))
  t_max    <- max(nperiods)
  
  # owner cluster of each cluster-period
  cID.period <- cp_info$clust_id
  
  # -------------------------
  # Initialize variance comps from lmer VarCorr
  # -------------------------
  vc1 <- as.data.frame(lme4::VarCorr(fm1))
  vc2 <- as.data.frame(lme4::VarCorr(fm2))
  
  get_vcov <- function(vc, grp_name) {
    v <- vc[vc$grp == grp_name, "vcov"]
    if (length(v) == 0) NA_real_ else as.numeric(v[1])
  }
  floorv <- 1e-4
  
  # cluster-level
  s2phi1 <- get_vcov(vc1, paste(cluster))
  s2phi2 <- get_vcov(vc2, paste(cluster))
  s2phi1 <- ifelse(!is.finite(s2phi1) || s2phi1 <= 0, floorv, s2phi1)
  s2phi2 <- ifelse(!is.finite(s2phi2) || s2phi2 <= 0, floorv, s2phi2)
  SigmaPhi <- diag(c(s2phi1, s2phi2))
  InvS2Phi <- scmSpillover::safe_solve(SigmaPhi, tol = 1e-10)
  
  # cluster-period level
  s2psi1 <- get_vcov(vc1, paste(cluster.period))
  s2psi2 <- get_vcov(vc2, paste(cluster.period))
  s2psi1 <- ifelse(!is.finite(s2psi1) || s2psi1 <= 0, floorv, s2psi1)
  s2psi2 <- ifelse(!is.finite(s2psi2) || s2psi2 <= 0, floorv, s2psi2)
  SigmaPsi <- diag(c(s2psi1, s2psi2))
  InvS2Psi <- scmSpillover::safe_solve(SigmaPsi, tol = 1e-10)
  
  # residual
  s2e1 <- get_vcov(vc1, "Residual")
  s2e2 <- get_vcov(vc2, "Residual")
  s2e1 <- ifelse(!is.finite(s2e1) || s2e1 <= 0, floorv, s2e1)
  s2e2 <- ifelse(!is.finite(s2e2) || s2e2 <= 0, floorv, s2e2)
  SigmaE <- diag(c(s2e1, s2e2))
  InvS2E <- scmSpillover::safe_solve(SigmaE, tol = 1e-10)
  
  # -------------------------
  # Prebuild Zjj per cluster
  # u_j = [b_j (K), s_{j1}(K),..., s_{jt}(K)]
  # -------------------------
  Zjj_list <- vector("list", n)
  
  for (j in seq_len(n)) {
    idx <- X_by_cluster[[j]]
    mj  <- length(idx)
    
    cp_ids_j <- IDp[idx]
    cp_levels_j <- unique(cp_ids_j)
    per_local <- match(cp_ids_j, cp_levels_j)
    
    q <- (1 + nperiods[j]) * K
    Zjj <- Matrix(0, nrow = mj * K, ncol = q, sparse = TRUE)
    
    for (r in seq_len(mj)) {
      row_block <- ((r - 1) * K + 1):((r - 1) * K + K)
      
      # cluster RE block
      Zjj[row_block, 1:K] <- Diagonal(K)
      
      # cluster-period RE block
      p_loc <- per_local[r]
      col_block <- (K + (p_loc - 1) * K + 1):(K + p_loc * K)
      Zjj[row_block, col_block] <- Diagonal(K)
    }
    
    Zjj_list[[j]] <- Zjj
  }
  
  # -------------------------
  # loglik (balanced closed-form)
  # theta = c(zeta(2*nvar),
  #           SigmaPhi upper(3),
  #           SigmaE   upper(3),
  #           SigmaPsi upper(3))
  # -------------------------
  loglik <- function(theta) {
    beta1 <- theta[1:nvar]
    beta2 <- theta[(nvar + 1):(2 * nvar)]
    
    sphi11 <- theta[(2 * nvar + 1)]
    sphi12 <- theta[(2 * nvar + 2)]
    sphi22 <- theta[(2 * nvar + 3)]
    
    se11   <- theta[(2 * nvar + 4)]
    se12   <- theta[(2 * nvar + 5)]
    se22   <- theta[(2 * nvar + 6)]
    
    spsi11 <- theta[(2 * nvar + 7)]
    spsi12 <- theta[(2 * nvar + 8)]
    spsi22 <- theta[(2 * nvar + 9)]
    
    SigmaPhi <- matrix(c(sphi11, sphi12, sphi12, sphi22), 2, 2)
    SigmaPsi <- matrix(c(spsi11, spsi12, spsi12, spsi22), 2, 2)
    SigmaE   <- matrix(c(se11,   se12,   se12,   se22),   2, 2)
    
    SigmaPhi <- (SigmaPhi + t(SigmaPhi)) / 2
    SigmaPsi <- (SigmaPsi + t(SigmaPsi)) / 2
    SigmaE   <- (SigmaE   + t(SigmaE))   / 2
    diag(SigmaPhi) <- pmax(diag(SigmaPhi), 1e-10)
    diag(SigmaPsi) <- pmax(diag(SigmaPsi), 1e-10)
    diag(SigmaE)   <- pmax(diag(SigmaE),   1e-10)
    
    InvS2E_loc <- scmSpillover::safe_solve(SigmaE, tol = 1e-10)
    
    tmp <- 0
    
    for (j in seq_len(n)) {
      idx <- X_by_cluster[[j]]
      Yj <- Y[idx, , drop = FALSE]
      Xj <- X[idx, , drop = FALSE]
      
      residj <- Yj - cbind(Xj %*% beta1, Xj %*% beta2)
      obs <- as.numeric(t(residj))
      
      psizes <- mp[cID.period == j]
      
      if (length(psizes) > 0 && all(psizes == psizes[1])) {
        # cluster-internal balanced branch
        t_j <- nperiods[j]
        N   <- psizes[1]
        
        tm1 <- t_j * (N - 1) * logdet2(SigmaE) +
          (t_j - 1) * logdet2(SigmaE + N * SigmaPsi) +
          logdet2(SigmaE + N * (SigmaPsi + t_j * SigmaPhi))
        
        InvSS2  <- scmSpillover::safe_solve(SigmaE + N * SigmaPsi, tol = 1e-10) - InvS2E_loc
        InvSS22 <- scmSpillover::safe_solve(SigmaE + N * (SigmaPsi + t_j * SigmaPhi), tol = 1e-10) -
          scmSpillover::safe_solve(SigmaE + N * SigmaPsi, tol = 1e-10)
        
        Invj <- kronecker(diag(1, nrow = t_j),
                          kronecker(diag(1, nrow = N), InvS2E_loc) +
                            kronecker(matrix(1, N, N), InvSS2) / N) +
          kronecker(matrix(1, t_j, t_j),
                    kronecker(matrix(1, N, N), InvSS22) / (t_j * N))
        
        tm2 <- as.numeric(t(obs) %*% Invj %*% obs)
        tmp <- tmp - 0.5 * (tm1 + tm2)
        
      } else {
        # cluster-internal unbalanced branch
        bdiag_s  <- matrix(0, nrow = 2 * sum(psizes), ncol = 2 * sum(psizes))
        last.row <- 0
        
        for (k in 1:nperiods[j]) {
          idxb <- (last.row + 1):(last.row + 2 * psizes[k])
          bdiag_s[idxb, idxb] <- kronecker(matrix(1, psizes[k], psizes[k]), SigmaPsi)
          last.row <- last.row + 2 * psizes[k]
        }
        
        Omega <- bdiag_s +
          kronecker(diag(1, nrow = m[j]), SigmaE) +
          kronecker(matrix(1, m[j], m[j]), SigmaPhi)
        
        Invj <- scmSpillover::safe_solve(Omega, tol = 1e-10)
        tm1  <- logdet2(Omega)
        tm2  <- as.numeric(t(obs) %*% Invj %*% obs)
        
        tmp <- tmp - 0.5 * (tm1 + tm2)
      }
    }
    
    tmp
  }
  
  # -------------------------
  # EM iterations
  # -------------------------
  zeta <- c(beta1, beta2)
  
  thetah <- c(zeta,
              c(SigmaPhi[!lower.tri(SigmaPhi)]),
              c(SigmaE[!lower.tri(SigmaE)]),
              c(SigmaPsi[!lower.tri(SigmaPsi)]))
  
  LLold <- tryCatch(loglik(thetah), error = function(e) NA_real_)
  if (!is.finite(LLold)) stop("Initial loglik failed (LLold not finite).")
  
  niter <- 1L
  delta <- 2 * epsilon
  
  while (niter <= maxiter && abs(delta) > epsilon) {
    
    ESSphi1    <- matrix(0, n, K)
    ESSphi2    <- array(0, dim = c(K, K, n))
    
    ESSpsi1    <- matrix(0, np, K)
    ESSpsi2    <- array(0, dim = c(K, K, np))
    
    ESSphipsi2 <- array(0, dim = c(K, K, np))
    
    for (j in seq_len(n)) {
      idx <- X_by_cluster[[j]]
      Yj <- Y[idx, , drop = FALSE]
      Xj <- X[idx, , drop = FALSE]
      mj <- nrow(Xj)
      
      residj <- Yj - cbind(Xj %*% beta1, Xj %*% beta2)
      yvec <- as.numeric(t(residj))
      
      Zjj <- Zjj_list[[j]]
      
      InvG <- bdiag_m(c(list(InvS2Phi), rep(list(InvS2Psi), nperiods[j])))
      InvR <- kronecker(Diagonal(mj), InvS2E)
      
      A   <- as.matrix(InvG + t(Zjj) %*% InvR %*% Zjj)
      Vj  <- scmSpillover::safe_solve(A, tol = 1e-10)
      Vj  <- as.matrix(Vj)
      
      Muj <- Vj %*% as.matrix(t(Zjj) %*% InvR %*% yvec)
      Muj <- as.numeric(Muj)
      
      Nuj <- Vj + tcrossprod(Muj)
      Nuj <- as.matrix(Nuj)
      
      q <- (1 + nperiods[j]) * K
      if (any(dim(Nuj) != c(q, q))) {
        stop("Nuj dim wrong at cluster j=", j,
             " dim=", paste(dim(Nuj), collapse = ","),
             " expected=", paste(c(q, q), collapse = ","))
      }
      
      # cluster b_j
      ESSphi1[j, ]    <- Muj[1:K]
      ESSphi2[,, j]   <- Nuj[1:K, 1:K, drop = FALSE]
      
      # cluster-period s_{jp}
      cp_levels <- unique(IDp[idx])
      
      for (p_loc in seq_len(nperiods[j])) {
        global_p <- cp_levels[p_loc]
        a <- K + (p_loc - 1) * K + 1
        b <- K + p_loc * K
        
        ESSpsi1[global_p, ] <- ESSpsi1[global_p, ] + as.numeric(Muj[a:b])
        
        ESSpsi2[,, global_p] <- ESSpsi2[,, global_p] +
          Nuj[a:b, a:b, drop = FALSE]
        
        ESSphipsi2[,, global_p] <- ESSphipsi2[,, global_p] +
          (Nuj[1:K, a:b, drop = FALSE] + Nuj[a:b, 1:K, drop = FALSE])
      }
    }
    
    # M-step: SigmaPhi, SigmaPsi
    SigmaPhi <- apply(ESSphi2, 1:2, sum) / n
    SigmaPhi <- (SigmaPhi + t(SigmaPhi)) / 2
    InvS2Phi <- scmSpillover::safe_solve(SigmaPhi, tol = 1e-10)
    
    SigmaPsi <- apply(ESSpsi2, 1:2, sum) / np
    SigmaPsi <- (SigmaPsi + t(SigmaPsi)) / 2
    InvS2Psi <- scmSpillover::safe_solve(SigmaPsi, tol = 1e-10)
    
    # M-step: zeta
    XXt   <- crossprod(X)
    Vzeta <- scmSpillover::safe_solve(kronecker(InvS2E, XXt), tol = 1e-10)
    
    rz1 <- crossprod(X, Y[, 1] - ESSphi1[ID, 1] - ESSpsi1[IDp, 1])
    rz2 <- crossprod(X, Y[, 2] - ESSphi1[ID, 2] - ESSpsi1[IDp, 2])
    
    zeta <- Vzeta %*% rbind(InvS2E[1, 1] * rz1 + InvS2E[1, 2] * rz2,
                            InvS2E[2, 1] * rz1 + InvS2E[2, 2] * rz2)
    zeta  <- as.numeric(zeta)
    beta1 <- zeta[1:nvar]
    beta2 <- zeta[(nvar + 1):(2 * nvar)]
    
    # M-step: SigmaE
    re <- Y - cbind(X %*% beta1, X %*% beta2)
    
    mp_w <- as.numeric(table(IDp))
    m_w  <- as.numeric(table(ID))
    
    rss <- crossprod(re) +
      rowSums(sweep(ESSphi2, 3, m_w,  FUN = "*"), dims = 2) +
      rowSums(sweep(ESSpsi2, 3, mp_w, FUN = "*"), dims = 2) -
      crossprod(ESSphi1, rowsum(re, ID)) - crossprod(rowsum(re, ID), ESSphi1) -
      crossprod(ESSpsi1, rowsum(re, IDp)) - crossprod(rowsum(re, IDp), ESSpsi1) +
      rowSums(sweep(ESSphipsi2, 3, mp_w, FUN = "*"), dims = 2)
    
    SigmaE <- rss / nrow(Y)
    SigmaE <- (SigmaE + t(SigmaE)) / 2
    InvS2E <- scmSpillover::safe_solve(SigmaE, tol = 1e-10)
    
    # Convergence
    thetah <- c(zeta,
                c(SigmaPhi[!lower.tri(SigmaPhi)]),
                c(SigmaE[!lower.tri(SigmaE)]),
                c(SigmaPsi[!lower.tri(SigmaPsi)]))
    
    LLnew <- tryCatch(loglik(thetah), error = function(e) NA_real_)
    if (!is.finite(LLnew)) stop("loglik became non-finite at iter=", niter)
    
    delta <- abs(LLnew - LLold)
    LLold <- LLnew
    niter <- niter + 1L
    
    if (verbose) cat(sprintf("iter=%d | delta=%.6e | loglik=%.6f\n", niter, delta, LLnew))
  }
  
  # -------------------------
  # Hessian-based SE (optional)
  # -------------------------
  thetah_final <- c(zeta,
                    c(SigmaPhi[!lower.tri(SigmaPhi)]),
                    c(SigmaE[!lower.tri(SigmaE)]),
                    c(SigmaPsi[!lower.tri(SigmaPsi)]))
  
  Vtheta <- matrix(NA_real_, length(thetah_final), length(thetah_final))
  SEcheck <- "SKIPPED"
  
  if (requireNamespace("numDeriv", quietly = TRUE)) {
    H <- try(numDeriv::hessian(function(th) loglik(th), thetah_final), silent = TRUE)
    if (!inherits(H, "try-error") && all(is.finite(H))) {
      H <- (H + t(H)) / 2
      G <- tryCatch(scmSpillover::safe_solve(-H, tol = 1e-10), error = function(e) NULL)
      if (!is.null(G) && all(is.finite(G))) {
        Vtheta <- G
        Vtheta <- (Vtheta + t(Vtheta)) / 2
        SEcheck <- if (all(is.finite(diag(Vtheta))) && min(diag(Vtheta)) > 0) "GOOD" else "WARN"
      } else {
        SEcheck <- "INVERT_FAIL"
      }
    } else {
      SEcheck <- "HESSIAN_FAIL"
    }
  }
  
  list(
    theta  = list(zeta = zeta, SigmaE = SigmaE, SigmaPhi = SigmaPhi, SigmaPsi = SigmaPsi),
    loglik = LLold,
    eps    = epsilon,
    iter   = niter,
    Vtheta = Vtheta,
    SEcheck = SEcheck,
    info = list(
      n_clusters = n,
      n_cluster_periods = np,
      nperiods = nperiods,
      t_max = t_max
    )
  )
}

# =========================================================
# 4) Real-data wrapper for EM-NE
# =========================================================
fit_em_ne_real <- function(dat, lambda = 1000, alpha = 0.05,
                               maxiter = 500, epsilon = 1e-4,
                               cost_scale = 1000) {
  
  dat <- as.data.frame(dat)
  
  dat$cluster <- factor(dat$cluster)
  dat$time    <- factor(dat$time)
  dat$site    <- factor(dat$site)
  
  # IMPORTANT:
  # cluster.period is defined by observed (cluster, time)
  dat$cluster.period <- interaction(dat$cluster, dat$time, drop = TRUE)
  
  # Keep ordering stable
  dat <- dat[order(dat$cluster, dat$time, dat$cluster.period), ]
  rownames(dat) <- NULL
  
  # EM-NE fixed effects:
  # keep SAME RHS across two outcomes: arm + time + site
  form1 <- out1        ~ arm + time + site + (1 | cluster) + (1 | cluster.period)
  form2 <- out2_scaled ~ arm + time + site + (1 | cluster) + (1 | cluster.period)
  
  fm1 <- tryCatch(
    suppressWarnings(lme4::lmer(form1, data = dat, REML = FALSE)),
    error = function(e) e
  )
  fm2 <- tryCatch(
    suppressWarnings(lme4::lmer(form2, data = dat, REML = FALSE)),
    error = function(e) e
  )
  
  if (inherits(fm1, "error") || inherits(fm2, "error")) {
    return(list(ok = FALSE, msg = "Initial lmer failed",
                dLOS = NA_real_, dE = NA_real_, dC = NA_real_,
                inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
                em = NULL))
  }
  
  em <- tryCatch(
    EM.estim_NE(
      data = dat,
      fm1 = fm1, fm2 = fm2,
      cluster = "cluster",
      cluster.period = "cluster.period",
      maxiter = maxiter,
      epsilon = epsilon,
      verbose = FALSE
    ),
    error = function(e) e
  )
  
  if (inherits(em, "error")) {
    return(list(ok = FALSE, msg = paste("EM_NE failed:", conditionMessage(em)),
                dLOS = NA_real_, dE = NA_real_, dC = NA_real_,
                inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
                em = NULL))
  }
  
  if (is.null(em$theta$zeta) || any(!is.finite(em$theta$zeta))) {
    return(list(ok = FALSE, msg = "Invalid EM estimates",
                dLOS = NA_real_, dE = NA_real_, dC = NA_real_,
                inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
                em = em))
  }
  
  nvar <- length(lme4::fixef(fm1))
  arm_idx <- which(names(lme4::fixef(fm1)) == "arm")
  if (length(arm_idx) != 1L) {
    return(list(ok = FALSE, msg = "arm coefficient not found uniquely",
                dLOS = NA_real_, dE = NA_real_, dC = NA_real_,
                inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
                em = em))
  }
  
  zeta <- as.numeric(em$theta$zeta)
  idx1 <- 1:nvar
  idx2 <- (nvar + 1):(2 * nvar)
  
  beta1 <- zeta[idx1]
  beta2 <- zeta[idx2]
  
  dLOS     <- as.numeric(beta1[arm_idx])
  dC_scaled <- as.numeric(beta2[arm_idx])
  dC       <- dC_scaled * cost_scale
  
  dE  <- -dLOS
  inb <- lambda * dE - dC
  
  Vtheta <- em$Vtheta
  if (is.null(Vtheta) || any(!is.finite(Vtheta)) || any(dim(Vtheta) < 2 * nvar)) {
    return(list(ok = TRUE, msg = "No valid Vtheta; INB SE unavailable",
                dLOS = dLOS, dE = dE, dC = dC,
                inb = inb, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
                em = em))
  }
  
  V11 <- Vtheta[idx1, idx1, drop = FALSE]
  V22 <- Vtheta[idx2, idx2, drop = FALSE]
  V12 <- Vtheta[idx1, idx2, drop = FALSE]
  
  vLOS          <- as.numeric(V11[arm_idx, arm_idx])
  vC_scaled     <- as.numeric(V22[arm_idx, arm_idx])
  cLOS_C_scaled <- as.numeric(V12[arm_idx, arm_idx])
  
  vC      <- vC_scaled * cost_scale^2
  cLOS_C  <- cLOS_C_scaled * cost_scale
  
  vE   <- vLOS
  cEC  <- -cLOS_C
  
  var_inb <- lambda^2 * vE + vC - 2 * lambda * cEC
  se <- sqrt(pmax(var_inb, 0))
  z  <- qnorm(1 - alpha / 2)
  
  list(ok = TRUE, msg = "OK",
       dLOS = dLOS, dE = dE, dC = dC,
       inb = inb, se = se,
       ci_l = inb - z * se,
       ci_u = inb + z * se,
       em = em)
}

# =========================================================
# 5) ICC / rho extractor for NESTED exchangeable
# =========================================================
calc_rho_ne <- function(SigmaPhi, SigmaPsi, SigmaE, cost_scale = 1) {
  stopifnot(is.matrix(SigmaPhi), is.matrix(SigmaPsi), is.matrix(SigmaE),
            all(dim(SigmaPhi) == c(2,2)),
            all(dim(SigmaPsi) == c(2,2)),
            all(dim(SigmaE)   == c(2,2)))
  
  # unscale cost dimension back to original units
  unscale_cov2 <- function(S, s) {
    S2 <- S
    S2[2,2] <- S2[2,2] * s^2
    S2[1,2] <- S2[1,2] * s
    S2[2,1] <- S2[2,1] * s
    S2
  }
  
  SigmaPhi_u <- unscale_cov2(SigmaPhi, cost_scale)
  SigmaPsi_u <- unscale_cov2(SigmaPsi, cost_scale)
  SigmaE_u   <- unscale_cov2(SigmaE,   cost_scale)
  
  SigmaTot <- SigmaPhi_u + SigmaPsi_u + SigmaE_u
  
  # Endpoint-specific ICCs
  rho0_E <- as.numeric((SigmaPhi_u[1,1] + SigmaPsi_u[1,1]) / SigmaTot[1,1]) # within-period
  rho1_E <- as.numeric(SigmaPhi_u[1,1] / SigmaTot[1,1])                      # between-period
  
  rho0_C <- as.numeric((SigmaPhi_u[2,2] + SigmaPsi_u[2,2]) / SigmaTot[2,2]) # within-period
  rho1_C <- as.numeric(SigmaPhi_u[2,2] / SigmaTot[2,2])                      # between-period
  
  # Between-endpoint correlations
  rho1_EC <- as.numeric(SigmaPhi_u[1,2] / sqrt(SigmaTot[1,1] * SigmaTot[2,2]))
  rho0_EC <- as.numeric((SigmaPhi_u[1,2] + SigmaPsi_u[1,2]) / sqrt(SigmaTot[1,1] * SigmaTot[2,2]))
  rho2_EC <- as.numeric((SigmaPhi_u[1,2] + SigmaPsi_u[1,2] + SigmaE_u[1,2]) / sqrt(SigmaTot[1,1] * SigmaTot[2,2]))
  
  c(
    rho0_E  = rho0_E,
    rho1_E  = rho1_E,
    rho0_C  = rho0_C,
    rho1_C  = rho1_C,
    rho0_EC = rho0_EC,
    rho1_EC = rho1_EC,
    rho2_EC = rho2_EC
  )
}

# =========================================================
# 9) TSB helpers
# =========================================================
fit_fe_inb_tsb <- function(df_long, lambda) {
  df <- df_long
  df$label  <- factor(as.character(df$label), levels = c("effect","cost"))
  df$time_f <- factor(df$time)
  
  X <- model.matrix(~ label * time_f + arm * label + label:factor(site), data = df)
  y <- as.numeric(df$yL)
  
  keep <- is.finite(y) & (rowSums(!is.finite(X)) == 0)
  y <- y[keep]; X <- X[keep, , drop = FALSE]
  if (nrow(X) < ncol(X)) return(NULL)
  
  fit <- tryCatch(lm.fit(X, y), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  
  beta <- fit$coefficients
  nm <- colnames(X)
  
  arm_idx <- which(nm == "arm")
  if (length(arm_idx) != 1L) return(NULL)
  
  int_idx <- which(grepl("^arm:label.*cost$|^label.*cost:arm$", nm))
  
  dLOS <- as.numeric(beta[arm_idx])
  dC   <- as.numeric(beta[arm_idx] + if (length(int_idx) >= 1L) beta[int_idx[1]] else 0)
  
  dE  <- -dLOS   # health gain = - raw LOS effect
  inb <- lambda * dE - dC
  
  if (!is.finite(inb)) return(NULL)
  list(inb = inb, dLOS = dLOS, dE = dE, dC = dC)
}

jackknife_inb_by_cluster_fe_tsb <- function(df_long, lambda) {
  clus <- unique(df_long$cluster)
  theta <- rep(NA_real_, length(clus))
  for (i in seq_along(clus)) {
    di <- df_long[df_long$cluster != clus[i], , drop = FALSE]
    fi <- fit_fe_inb_tsb(di, lambda)
    theta[i] <- if (is.null(fi)) NA_real_ else fi$inb
  }
  theta[is.finite(theta)]
}

bca_ci_tsb <- function(boot_vals, t0, jack_vals, conf = 0.95) {
  boot_vals <- boot_vals[is.finite(boot_vals)]
  if (length(boot_vals) < 10) return(c(NA_real_, NA_real_))
  
  alpha <- (1 - conf) / 2
  z_low  <- qnorm(alpha)
  z_high <- qnorm(1 - alpha)
  
  prop <- mean(boot_vals < t0)
  prop <- min(max(prop, 1e-12), 1 - 1e-12)
  z0   <- qnorm(prop)
  
  a <- 0
  if (length(jack_vals) >= 3 && all(is.finite(jack_vals))) {
    tdot <- mean(jack_vals)
    num  <- sum((tdot - jack_vals)^3)
    den  <- 6 * (sum((tdot - jack_vals)^2))^(3/2)
    if (is.finite(num) && is.finite(den) && den > 0) a <- num / den
  }
  
  adj_prob <- function(z) {
    denom <- 1 - a * (z0 + z)
    if (!is.finite(denom) || denom == 0) return(NA_real_)
    pnorm(z0 + (z0 + z) / denom)
  }
  
  probs <- c(adj_prob(z_low), adj_prob(z_high))
  if (any(!is.finite(probs))) {
    return(as.numeric(quantile(boot_vals, probs = c(alpha, 1 - alpha),
                               type = 6, names = FALSE)))
  }
  
  probs <- pmin(pmax(probs, 0), 1)
  if (!is.finite(probs[1]) || !is.finite(probs[2]) || probs[1] >= probs[2]) {
    return(as.numeric(quantile(boot_vals, probs = c(alpha, 1 - alpha),
                               type = 6, names = FALSE)))
  }
  
  as.numeric(quantile(boot_vals, probs = probs, type = 6, names = FALSE))
}

bootstrap_two_stage_noshrink <- function(df_long, relabel_clusters = TRUE) {
  clusters <- sort(unique(df_long$cluster))
  picked   <- sample(clusters, length(clusters), replace = TRUE)
  
  out_list <- vector("list", length(picked))
  
  for (b in seq_along(picked)) {
    cj <- picked[b]
    di <- df_long[df_long$cluster == cj, , drop = FALSE]
    if (!nrow(di)) next
    
    new_cluster <- if (relabel_clusters) paste0(as.character(cj), "_b", b) else as.character(cj)
    di$cluster <- new_cluster
    
    obs <- unique(di$obsid)
    n_pairs <- length(obs)
    if (n_pairs <= 0) next
    
    draw <- sample(obs, n_pairs, replace = TRUE)
    
    sub_list <- vector("list", length(draw))
    for (t in seq_along(draw)) {
      dj <- di[di$obsid == draw[t], , drop = FALSE]
      dj$obsid <- paste0(new_cluster, "_p", t)
      sub_list[[t]] <- dj
    }
    out_list[[b]] <- do.call(rbind, sub_list)
  }
  
  out <- do.call(rbind, out_list)
  rownames(out) <- NULL
  out
}

bootstrap_two_stage_noshrink_by_period <- function(df_long, relabel_clusters = TRUE) {
  clusters <- sort(unique(df_long$cluster))
  picked   <- sample(clusters, length(clusters), replace = TRUE)
  
  out_list <- vector("list", length(picked))
  
  for (b in seq_along(picked)) {
    cj <- picked[b]
    di <- df_long[df_long$cluster == cj, , drop = FALSE]
    if (!nrow(di)) next
    
    new_cluster <- if (relabel_clusters) paste0(as.character(cj), "_b", b) else as.character(cj)
    di$cluster <- new_cluster
    
    periods <- sort(unique(di$time))
    per_list <- vector("list", length(periods))
    
    for (pp in seq_along(periods)) {
      tt  <- periods[pp]
      dit <- di[di$time == tt, , drop = FALSE]
      if (!nrow(dit)) next
      
      obs_t <- unique(dit$obsid)
      n_t   <- length(obs_t)
      if (n_t <= 0) next
      
      draw_t <- sample(obs_t, n_t, replace = TRUE)
      
      sub_list <- vector("list", length(draw_t))
      for (k in seq_along(draw_t)) {
        dj <- dit[dit$obsid == draw_t[k], , drop = FALSE]
        dj$obsid <- paste0(new_cluster, "_t", tt, "_p", k)
        sub_list[[k]] <- dj
      }
      per_list[[pp]] <- do.call(rbind, sub_list)
    }
    
    out_list[[b]] <- do.call(rbind, per_list)
  }
  
  out <- do.call(rbind, out_list)
  rownames(out) <- NULL
  out
}

TSB_no_shrink_BCa <- function(df_long, lambda, R = 200, conf = 0.95, seed = NULL,
                              relabel_clusters = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  
  plug <- fit_fe_inb_tsb(df_long, lambda)
  if (is.null(plug)) return(list(ok = FALSE))
  t0 <- plug$inb
  
  boot_vals <- numeric(R)
  for (r in seq_len(R)) {
    df_b <- bootstrap_two_stage_noshrink(df_long, relabel_clusters)
    fb   <- fit_fe_inb_tsb(df_b, lambda)
    boot_vals[r] <- if (is.null(fb)) NA_real_ else fb$inb
  }
  boot_vals <- boot_vals[is.finite(boot_vals)]
  if (length(boot_vals) < 10) return(list(ok = FALSE))
  
  se   <- sd(boot_vals)
  jack <- jackknife_inb_by_cluster_fe_tsb(df_long, lambda)
  ci   <- bca_ci_tsb(boot_vals, t0, jack, conf)
  
  list(ok = TRUE, inb = t0, se = se, ci_bca = ci)
}

TSB_no_shrink_BCa_by_period <- function(df_long, lambda, R = 200, conf = 0.95, seed = NULL,
                                        relabel_clusters = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  
  plug <- fit_fe_inb_tsb(df_long, lambda)
  if (is.null(plug)) return(list(ok = FALSE))
  t0 <- plug$inb
  
  boot_vals <- numeric(R)
  for (r in seq_len(R)) {
    df_b <- bootstrap_two_stage_noshrink_by_period(df_long, relabel_clusters)
    fb   <- fit_fe_inb_tsb(df_b, lambda)
    boot_vals[r] <- if (is.null(fb)) NA_real_ else fb$inb
  }
  boot_vals <- boot_vals[is.finite(boot_vals)]
  if (length(boot_vals) < 10) return(list(ok = FALSE))
  
  se   <- sd(boot_vals)
  jack <- jackknife_inb_by_cluster_fe_tsb(df_long, lambda)
  ci   <- bca_ci_tsb(boot_vals, t0, jack, conf)
  
  list(ok = TRUE, inb = t0, se = se, ci_bca = ci)
}



# =========================================================
# Common result-row helpers
# =========================================================
na_result_row <- function(model) {
  data.frame(
    model = model,
    dLOS = NA_real_, dE = NA_real_, dC = NA_real_,
    inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
    stringsAsFactors = FALSE
  )
}

row_from_gee <- function(model, ext, inb_res) {
  if (is.null(ext) || is.null(inb_res)) return(na_result_row(model))
  data.frame(
    model = model,
    dLOS = as.numeric(ext$b_eff),
    dE   = as.numeric(-ext$b_eff),
    dC   = as.numeric(ext$b_cost),
    inb  = as.numeric(inb_res["inb"]),
    se   = as.numeric(inb_res["se"]),
    ci_l = as.numeric(inb_res["ci_l"]),
    ci_u = as.numeric(inb_res["ci_u"]),
    stringsAsFactors = FALSE
  )
}

row_from_em <- function(model, res) {
  if (is.null(res) || !isTRUE(res$ok)) return(na_result_row(model))
  data.frame(
    model = model,
    dLOS = as.numeric(res$dLOS),
    dE   = as.numeric(res$dE),
    dC   = as.numeric(res$dC),
    inb  = as.numeric(res$inb),
    se   = as.numeric(res$se),
    ci_l = as.numeric(res$ci_l),
    ci_u = as.numeric(res$ci_u),
    stringsAsFactors = FALSE
  )
}

row_from_tsb <- function(model, plug, res) {
  if (is.null(plug) || is.null(res) || !isTRUE(res$ok)) return(na_result_row(model))
  data.frame(
    model = model,
    dLOS = as.numeric(plug$dLOS),
    dE   = as.numeric(plug$dE),
    dC   = as.numeric(plug$dC),
    inb  = as.numeric(res$inb),
    se   = as.numeric(res$se),
    ci_l = as.numeric(res$ci_bca[1]),
    ci_u = as.numeric(res$ci_bca[2]),
    stringsAsFactors = FALSE
  )
}



# =========================================================
# 10) RUN ALL 8 METHODS IN REQUESTED ORDER: GEE -> EM -> TSB
# =========================================================
set.seed(SEED0)
result_rows <- list()

# ---------------------------------------------------------
# GEE 1: unscaled independence + CR3
# ---------------------------------------------------------
cat("\n=========================================================\n")
cat("1) GEE-IND\n")
cat("=========================================================\n")
g_ind_ext <- fit_gee_ind_cr3(long, form_fe)
if (is.null(g_ind_ext)) {
  res_gi <- NULL
  result_rows[[1]] <- na_result_row("GEE-IND")
} else {
  cat(sprintf("dLOS = %.6f\n", g_ind_ext$b_eff))
  cat(sprintf("dE   = %.6f\n", -g_ind_ext$b_eff))
  cat(sprintf("dC   = %.6f\n", g_ind_ext$b_cost))
  res_gi <- to_inb(g_ind_ext, LAMBDA, ALPHA)
  print(res_gi)
  result_rows[[1]] <- row_from_gee("GEE-IND", g_ind_ext, res_gi)
}

# ---------------------------------------------------------
# GEE 2: unscaled exchangeable + CR3
# ---------------------------------------------------------
cat("\n=========================================================\n")
cat("2) GEE-EXCH\n")
cat("=========================================================\n")
g_exc_ext <- fit_gee_exch_cr3(long, form_fe)
if (is.null(g_exc_ext)) {
  res_ge <- NULL
  result_rows[[2]] <- na_result_row("GEE-EXCH")
} else {
  cat(sprintf("dLOS = %.6f\n", g_exc_ext$b_eff))
  cat(sprintf("dE   = %.6f\n", -g_exc_ext$b_eff))
  cat(sprintf("dC   = %.6f\n", g_exc_ext$b_cost))
  res_ge <- to_inb(g_exc_ext, LAMBDA, ALPHA)
  print(res_ge)
  result_rows[[2]] <- row_from_gee("GEE-EXCH", g_exc_ext, res_ge)
}

# ---------------------------------------------------------
# GEE 3: scaled independence + CR3
# ---------------------------------------------------------
cat("\n=========================================================\n")
cat("3) GEE-IND-scaled\n")
cat("=========================================================\n")
g_ind_s_ext <- fit_scaled_gee_cr3(
  long_scaled, corstr = "independence",
  sigma_E = sigma_E_hat, sigma_C = sigma_C_hat
)
if (is.null(g_ind_s_ext)) {
  res_gis <- NULL
  result_rows[[3]] <- na_result_row("GEE-IND-scaled")
} else {
  cat(sprintf("dLOS = %.6f\n", g_ind_s_ext$b_eff))
  cat(sprintf("dE   = %.6f\n", -g_ind_s_ext$b_eff))
  cat(sprintf("dC   = %.6f\n", g_ind_s_ext$b_cost))
  res_gis <- to_inb(g_ind_s_ext, LAMBDA, ALPHA)
  print(res_gis)
  result_rows[[3]] <- row_from_gee("GEE-IND-scaled", g_ind_s_ext, res_gis)
}

# ---------------------------------------------------------
# GEE 4: scaled exchangeable + CR3
# ---------------------------------------------------------
cat("\n=========================================================\n")
cat("4) GEE-EXCH-scaled\n")
cat("=========================================================\n")
g_exc_s_ext <- fit_scaled_gee_cr3(
  long_scaled, corstr = "exchangeable",
  sigma_E = sigma_E_hat, sigma_C = sigma_C_hat
)
if (is.null(g_exc_s_ext)) {
  res_ges <- NULL
  result_rows[[4]] <- na_result_row("GEE-EXCH-scaled")
} else {
  cat(sprintf("dLOS = %.6f\n", g_exc_s_ext$b_eff))
  cat(sprintf("dE   = %.6f\n", -g_exc_s_ext$b_eff))
  cat(sprintf("dC   = %.6f\n", g_exc_s_ext$b_cost))
  res_ges <- to_inb(g_exc_s_ext, LAMBDA, ALPHA)
  print(res_ges)
  result_rows[[4]] <- row_from_gee("GEE-EXCH-scaled", g_exc_s_ext, res_ges)
}

# ---------------------------------------------------------
# EM 5: EM-EXCH (simple exchangeable)
# ---------------------------------------------------------
cat("\n=========================================================\n")
cat("5) EM-EXCH\n")
cat("=========================================================\n")
res_em_exch <- fit_em_exch_real(
  dt_em,
  lambda = LAMBDA,
  alpha = ALPHA,
  maxiter = MAXITER_EM,
  epsilon = EPSILON_EM,
  cost_scale = COST_SCALE
)
cat("status:", res_em_exch$msg, "\n")
if (!is.null(res_em_exch$em)) {
  cat("iter:   ", res_em_exch$em$iter, "\n")
  cat("loglik: ", res_em_exch$em$loglik, "\n")
  cat("SEcheck:", res_em_exch$em$SEcheck, "\n")
}
cat("dLOS:", res_em_exch$dLOS, "\n")
cat("dE:  ", res_em_exch$dE, "\n")
cat("dC:  ", res_em_exch$dC, "\n")
print(c(inb = res_em_exch$inb, se = res_em_exch$se,
        ci_l = res_em_exch$ci_l, ci_u = res_em_exch$ci_u))
result_rows[[5]] <- row_from_em("EM-EXCH", res_em_exch)

# Optional correlation diagnostics for EM-EXCH
if (!is.null(res_em_exch$em) && isTRUE(res_em_exch$em$ok)) {
  rho_em_exch <- calc_rho_simple_exchangeable(
    res_em_exch$em$theta$SigmaPhi,
    res_em_exch$em$theta$SigmaE,
    cost_scale = COST_SCALE
  )
  cat("\n--- EM-EXCH ICC / rho diagnostics ---\n")
  print(rho_em_exch)
}

# ---------------------------------------------------------
# EM 6: EM-NE (nested exchangeable)
# ---------------------------------------------------------
cat("\n=========================================================\n")
cat("6) EM-NE\n")
cat("=========================================================\n")
res_em_ne <- fit_em_ne_real(
  dt_em,
  lambda = LAMBDA,
  alpha = ALPHA,
  maxiter = MAXITER_EM,
  epsilon = EPSILON_EM,
  cost_scale = COST_SCALE
)
cat("status:", res_em_ne$msg, "\n")
if (!is.null(res_em_ne$em)) {
  cat("iter:   ", res_em_ne$em$iter, "\n")
  cat("loglik: ", res_em_ne$em$loglik, "\n")
  cat("SEcheck:", res_em_ne$em$SEcheck, "\n")
  if (!is.null(res_em_ne$em$info)) {
    cat("n_clusters:        ", res_em_ne$em$info$n_clusters, "\n")
    cat("n_cluster_periods: ", res_em_ne$em$info$n_cluster_periods, "\n")
    cat("t_max:             ", res_em_ne$em$info$t_max, "\n")
  }
}
cat("dLOS:", res_em_ne$dLOS, "\n")
cat("dE:  ", res_em_ne$dE, "\n")
cat("dC:  ", res_em_ne$dC, "\n")
print(c(inb = res_em_ne$inb, se = res_em_ne$se,
        ci_l = res_em_ne$ci_l, ci_u = res_em_ne$ci_u))
result_rows[[6]] <- row_from_em("EM-NE", res_em_ne)

# Optional correlation diagnostics for EM-NE
if (!is.null(res_em_ne$em)) {
  rho_em_ne <- calc_rho_ne(
    res_em_ne$em$theta$SigmaPhi,
    res_em_ne$em$theta$SigmaPsi,
    res_em_ne$em$theta$SigmaE,
    cost_scale = COST_SCALE
  )
  cat("\n--- EM-NE ICC / rho diagnostics ---\n")
  print(rho_em_ne)
}

# ---------------------------------------------------------
# TSB 7: no-shrink BCa
# ---------------------------------------------------------
cat("\n=========================================================\n")
cat("7) TSB\n")
cat("=========================================================\n")
plug_tsb <- fit_fe_inb_tsb(long, LAMBDA)
if (is.null(plug_tsb)) {
  tsb1 <- list(ok = FALSE)
  result_rows[[7]] <- na_result_row("TSB")
} else {
  cat(sprintf("dLOS = %.6f\n", plug_tsb$dLOS))
  cat(sprintf("dE   = %.6f\n", plug_tsb$dE))
  cat(sprintf("dC   = %.6f\n", plug_tsb$dC))
  tsb1 <- TSB_no_shrink_BCa(
    long, LAMBDA,
    R = R_BOOT_TSB,
    conf = 1 - ALPHA,
    seed = SEED0 + 111
  )
  if (isTRUE(tsb1$ok)) {
    print(c(inb = tsb1$inb, se = tsb1$se,
            ci_l = tsb1$ci_bca[1], ci_u = tsb1$ci_bca[2]))
  } else {
    cat("TSB failed.\n")
  }
  result_rows[[7]] <- row_from_tsb("TSB", plug_tsb, tsb1)
}

# ---------------------------------------------------------
# TSB 8: no-shrink BCa, period-preserving Stage 2
# ---------------------------------------------------------
cat("\n=========================================================\n")
cat("8) TSB-PP\n")
cat("=========================================================\n")
plug_tsb_period <- fit_fe_inb_tsb(long, LAMBDA)
if (is.null(plug_tsb_period)) {
  tsb2 <- list(ok = FALSE)
  result_rows[[8]] <- na_result_row("TSB-PP")
} else {
  cat(sprintf("dLOS = %.6f\n", plug_tsb_period$dLOS))
  cat(sprintf("dE   = %.6f\n", plug_tsb_period$dE))
  cat(sprintf("dC   = %.6f\n", plug_tsb_period$dC))
  tsb2 <- TSB_no_shrink_BCa_by_period(
    long, LAMBDA,
    R = R_BOOT_TSB,
    conf = 1 - ALPHA,
    seed = SEED0 + 222
  )
  if (isTRUE(tsb2$ok)) {
    print(c(inb = tsb2$inb, se = tsb2$se,
            ci_l = tsb2$ci_bca[1], ci_u = tsb2$ci_bca[2]))
  } else {
    cat("TSB-PP failed.\n")
  }
  result_rows[[8]] <- row_from_tsb("TSB-PP", plug_tsb_period, tsb2)
}

# =========================================================
# 11) FINAL UNIFIED SUMMARY TABLE
# =========================================================
out_tab <- bind_rows(result_rows)

cat("\n=========================================================\n")
cat("FINAL SUMMARY — ALL 8 METHODS\n")
cat("=========================================================\n")
print(out_tab, row.names = FALSE)

cat("\nCommon analysis sample size:", nrow(dt), "individual rows\n")
cat("All final effects/costs/INBs are on ORIGINAL units.\n")
cat("DONE.\n")

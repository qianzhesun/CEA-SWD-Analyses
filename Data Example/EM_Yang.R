#!/usr/bin/env Rscript

# =========================================================
#  REAL DATA — Stepped-Wedge CEA (Bivariate) : EM-Yang ONLY
#
#  What this script does:
#    1) Read real SW-CRT data (effect=out_cont_1, cost=out_cont_3)
#    2) Drop incomplete outcome pairs (if either out1/out2 missing)
#    3) Fit Yang-style EM bivariate mixed model:
#         - random intercept at CLUSTER level only: (1 | cluster)
#         - fixed effects (same RHS for both outcomes): arm + time + site
#    4) Report:
#         - dLOS (arm coefficient for LOS), dE = -dLOS, and dC
#         - INB = lambda * dE - dC
#
#  Key bugfixes included:
#    - Correct per-row cluster indexing: ID <- as.integer(data$cluster)
#    - Consistent matrix vectorization: flatten Sigma via c(t(Sigma)) to match byrow=TRUE
#    - Optional cost scaling for numerical stability (default /1000)
# =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(nlme)
  library(Matrix)
  library(numDeriv)
})

options(contrasts = c("contr.treatment", "contr.poly"))

# =========================================================
# 0) User settings
# =========================================================
f <- "/gpfs/gibbs/project/li_fan/qs78/CEA-SWD-Project/Final_version/Data_Example/Haines_29088237/Standardized data/trial_data.csv"

LAMBDA <- 216
ALPHA  <- 0.05
SEED0  <- 1

MAXITER <- 500
EPSILON <- 1e-4

DROP_INCOMPLETE_PAIRS <- TRUE

# Cost scaling for numerical stability:
# - Model uses out2_scaled = out2 / COST_SCALE
# - INB reported back in ORIGINAL cost units
COST_SCALE <- 1000  # change to 1 to disable scaling

# =========================================================
# 1) Read + map variables
# =========================================================
cat("[INFO] Reading:", f, "\n")
dt <- fread(f)

stopifnot(all(c("id_cluster", "site", "time", "trt") %in% names(dt)))
stopifnot(all(c("out_cont_1","out_cont_3") %in% names(dt)))
#stopifnot(all(c("out_cont_2","out_cont_3") %in% names(dt)))

dt <- dt %>%
  mutate(
    cluster = factor(as.integer(id_cluster)),
    site    = factor(as.integer(site)),
    time    = factor(as.integer(time)),
    arm     = as.numeric(as.integer(trt)),
    out1    = as.numeric(out_cont_1),     # effect
    #out1    = as.numeric(out_cont_2),     # effect
    out2    = as.numeric(out_cont_3)      # cost (original units)
  )

cat("\n=== UNIQUES ===\n")
cat("clusters:", length(unique(dt$cluster)), "\n")
cat("sites:   ", length(unique(dt$site)), "\n")
cat("times:   ", length(unique(dt$time)), "\n")
cat("arm lvls:", paste(sort(unique(dt$arm)), collapse = ", "), "\n")

# =========================================================
# 2) Pair-level missingness: drop incomplete pairs
# =========================================================
dt <- dt %>%
  mutate(miss_pair = (!is.finite(out1)) | (!is.finite(out2)))

cat("\n=== MISSINGNESS (pair-level) ===\n")
cat("Total rows:", nrow(dt), "\n")
cat("Rows with missing out1/out2:", sum(dt$miss_pair), "\n")

if (DROP_INCOMPLETE_PAIRS) {
  dt <- dt %>% filter(!miss_pair)
  cat("[INFO] After dropping incomplete pairs:", nrow(dt), "rows remain.\n")
} else {
  stop("[ERROR] This script assumes DROP_INCOMPLETE_PAIRS=TRUE (current EM implementation does not handle NA outcomes).")
}

# Apply cost scaling for stability
dt <- dt %>% mutate(out2_scaled = out2 / COST_SCALE)

# =========================================================
# 3) Yang-style EM (cluster random intercept only)
# =========================================================
EM.estim_Yang <- function(data, formula1, formula2,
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
  
  fm1 <- tryCatch(lme(formula1, random = ~1 | cluster, data = data),
                  error = function(e) e)
  fm2 <- tryCatch(lme(formula2, random = ~1 | cluster, data = data),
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
  
  zeta <- c(as.numeric(fixef(fm1)), as.numeric(fixef(fm2)))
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
  s2phi1 <- as.numeric(VarCorr(fm1)[1, 1]); s2phi1 <- ifelse(!is.finite(s2phi1) || s2phi1 <= 0, floorv, s2phi1)
  s2phi2 <- as.numeric(VarCorr(fm2)[1, 1]); s2phi2 <- ifelse(!is.finite(s2phi2) || s2phi2 <= 0, floorv, s2phi2)
  s2e1   <- as.numeric(VarCorr(fm1)[2, 1]); s2e1   <- ifelse(!is.finite(s2e1)   || s2e1   <= 0, floorv, s2e1)
  s2e2   <- as.numeric(VarCorr(fm2)[2, 1]); s2e2   <- ifelse(!is.finite(s2e2)   || s2e2   <= 0, floorv, s2e2)
  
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

fit_em_yang_real <- function(dat, lambda = 1000, alpha = 0.05,
                             maxiter = 500, epsilon = 1e-4,
                             cost_scale = 1000) {
  
  # IMPORTANT: no factor() wrapping since dt$time and dt$site are already factors
  form1 <- out1        ~ arm + time + site
  form2 <- out2_scaled ~ arm + time + site
  
  em <- EM.estim_Yang(dat, form1, form2, maxiter = maxiter, epsilon = epsilon, verbose = FALSE)
  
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
# 4) ICC / rho extractor for SIMPLE exchangeable (Table 5)
#    From Yang EM outputs: SigmaPhi (cluster RE), SigmaE (residual)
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
# Run
# =========================================================
set.seed(SEED0)

cat("\n=== FIT: EM-Yang (real data) ===\n")
res <- fit_em_yang_real(dt, lambda = LAMBDA, alpha = ALPHA,
                        maxiter = MAXITER, epsilon = EPSILON,
                        cost_scale = COST_SCALE)

if (!is.null(res$em)) {
  cat("\n--- EM diagnostics ---\n")
  cat("ok:     ", isTRUE(res$em$ok), "\n")
  cat("iter:   ", res$em$iter, "\n")
  cat("loglik: ", res$em$loglik, "\n")
  cat("SEcheck:", res$em$SEcheck, "\n")
}


cat("\n--- Treatment effects (arm coefficient) ---\n")
cat("dLOS (raw effect outcome):", res$dLOS, "\n")
cat("dE   (health gain = -dLOS):", res$dE, "\n")
cat("dC   (cost, ORIGINAL units):", res$dC, "\n")

cat("\n--- INB (lambda * dE - dC) ---\n")
print(c(inb = res$inb, se = res$se, ci_l = res$ci_l, ci_u = res$ci_u))

# =========================================================
# 5) Report ICC/rho from Yang EM
# =========================================================
if (!is.null(res$em) && isTRUE(res$em$ok)) {
  SigmaPhi_hat <- res$em$theta$SigmaPhi
  SigmaE_hat   <- res$em$theta$SigmaE
  
  rho_hat <- calc_rho_simple_exchangeable(SigmaPhi_hat, SigmaE_hat, cost_scale = COST_SCALE)
  
  cat("\n--- ICC / rho (Simple exchangeable; Table 5) ---\n")
  print(rho_hat)
} else {
  cat("\n--- ICC / rho ---\n")
  cat("Not available (EM failed).\n")
}
cat("\nDONE.\n")


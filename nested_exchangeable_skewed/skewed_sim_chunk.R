#!/usr/bin/env Rscript

# =========================================================
#  Stepped-Wedge CEA Scenario 3: Nested Exchangeable DGP with Skewed Costs
#  Log-normal Cost + Normal Effect (Chunk Runner)
#  Per replicate (same dataset):
#    1) LMM-NE            -> model-based SE (Hessian)
#    2) LMM-EXCH              -> model-based SE (Hessian; Yang-style EM generalized)
#    3) GEE-IND              -> CR3 robust SE
#    4) GEE-EXCH             -> CR3 robust SE
#    5) TSB
#    6) TSB-PP
#  Output: one RDS per SLURM array task into OUT_DIR
# =========================================================

suppressPackageStartupMessages({
  library(geepack)
  library(nlme)
  library(sandwich)
  library(clubSandwich)
  library(MASS)
  library(lme4)
  library(Matrix)
  library(numDeriv)
  if (!requireNamespace("scmSpillover", quietly = TRUE)) {
    stop("Package 'scmSpillover' not installed. Please install it before submitting jobs.")
  }
  library(scmSpillover)
  # -----------------------------------
})

options(contrasts = c("contr.treatment", "contr.poly"))

# -------------------------------
# 0) Helpers: CLI & SLURM helpers
# -------------------------------
get_task_id <- function() {
  x <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA)
  if (!is.na(x) && nzchar(x)) return(as.integer(x))
  args <- commandArgs(TRUE)
  hit <- args[grepl("^--task=", args)]
  if (length(hit)) return(as.integer(sub("^--task=", "", hit[1])))
  1L
}
# Complete case
get_task_cnt <- function() {
  x <- Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = NA)
  if (!is.na(x) && nzchar(x)) return(as.integer(x))
  args <- commandArgs(TRUE)
  hit <- args[grepl("^--tasks=", args)]
  if (length(hit)) return(as.integer(sub("^--tasks=", "", hit[1])))
  1L
}

# If meet undetermined
#get_task_cnt <- function() {
#  args <- commandArgs(TRUE)
#  hit <- args[grepl("^--tasks=", args)]
#  if (length(hit)) return(as.integer(sub("^--tasks=", "", hit[1])))

#  x <- Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = NA)
#  if (!is.na(x) && nzchar(x)) return(as.integer(x))

#  1L
#}

get_arg_num <- function(flag, default) {
  args <- commandArgs(TRUE)
  hit <- args[grepl(paste0("^", flag, "="), args)]
  if (length(hit)) as.numeric(sub(paste0("^", flag, "="), "", hit[1])) else default
}
get_arg_str <- function(flag, default) {
  args <- commandArgs(TRUE)
  hit <- args[grepl(paste0("^", flag, "="), args)]
  if (length(hit)) sub(paste0("^", flag, "="), "", hit[1]) else default
}

TASK_ID    <- get_task_id()
TASK_CNT   <- get_task_cnt()
NSIM_TOT   <- as.integer(get_arg_num("--nsim_total", 2000))
SEED0      <- as.integer(get_arg_num("--seed0", 1))
LAMBDA     <- as.numeric(get_arg_num("--lambda", 1000))
ALPHA      <- as.numeric(get_arg_num("--alpha", 0.05))
R_BOOT_TSB <- as.integer(get_arg_num("--R_boot_tsb", 200))
OUT_DIR    <- get_arg_str("--out_dir", "/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/scenario3_skewed_lognormal/nested_exchangeable/logvar=0.5_rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.5_I=16_J=5_r=0.025/rds_out")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("[INFO] Task %d/%d | nsim_total=%d | seed0=%d | lambda=%.1f | alpha=%.3f\n",
            TASK_ID, TASK_CNT, NSIM_TOT, SEED0, LAMBDA, ALPHA))
cat("[INFO] Output dir:", normalizePath(OUT_DIR), "\n")


# -----------------------------------
# 1) Data generator (Scenario 3: Nested Exchangeable + Skewed Costs)
#   - cross-sectional SW-CRT
#   - bivariate (K=2): out1=normal Effect, out2=log-normal Cost
#   - random effects on the joint latent scale:
#       cluster (b_i) + cluster-by-period (s_ij) + residual (e_ijk)
#   - Cost is generated on the original monetary scale as
#       C_ijk = mean_C_ij * exp(L_ijk - cost_logvar/2)
#     so E(C_ijk | arm, period) = mean_C_ij.
#   - The latent log-cost variance components are calibrated so that
#     rho0C and rho1C are the original-scale within-period and
#     between-period cost ICCs, respectively.
#   - The Effect/log-Cost covariances are calibrated so that
#     rho0EC, rho1EC, and rho2EC are original-scale correlations.
# -----------------------------------
datagen <- function(n, m, K = 2,
                    r,
                    rho0E, rho1E,
                    rho0C, rho1C,
                    rho0EC, rho1EC, rho2EC,
                    eff, time.eff,
                    cost_logvar,
                    cost_mean0) {
  
  stopifnot(K == 2)
  if ((length(time.eff) %% K) != 0) stop("length(time.eff) must be K*(nperiods-1)")
  
  # cv controls cluster-size variation only; it does NOT control cost skewness.
  cv <- 0
  
  # ---- 1) Basic checks and marginal effect variance ----
  if (!is.finite(r) || r <= 0) stop("r must be positive.")
  if (!is.finite(cost_logvar) || cost_logvar <= 0) {
    stop("cost_logvar must be positive.")
  }
  if (!is.finite(cost_mean0) || cost_mean0 <= 0) {
    stop("cost_mean0 must be positive.")
  }
  if (!(0 <= rho1E && rho1E <= rho0E && rho0E < 1)) {
    stop("Require 0 <= rho1E <= rho0E < 1.")
  }
  if (!(0 <= rho1C && rho1C <= rho0C && rho0C < 1)) {
    stop("Require 0 <= rho1C <= rho0C < 1.")
  }
  
  sigma_E <- 1
  sigma_C_reference <- sigma_E / r
  sigma_E_sq <- sigma_E^2
  
  # For C = mean_C * exp(L - cost_logvar/2):
  # Var(C)/E(C)^2 = exp(cost_logvar)-1.
  cost_var_factor <- expm1(cost_logvar)
  cost_cv <- sqrt(cost_var_factor)
  
  # ---- 2) Normal Effect variance components ----
  # rho0E = (sigma_bE^2 + sigma_sE^2) / sigma_E^2
  # rho1E = sigma_bE^2 / sigma_E^2
  s2_bE <- rho1E * sigma_E_sq
  s2_sE <- (rho0E - rho1E) * sigma_E_sq
  s2_eE <- (1 - rho0E) * sigma_E_sq
  
  # ---- 3) Latent log-Cost variance components ----
  # For two log-normal costs with shared latent covariance q,
  # Corr(C_a, C_b) = {exp(q)-1}/{exp(cost_logvar)-1}.
  # Therefore these choices preserve rho1C and rho0C on the
  # original monetary scale.
  s2_bC <- log1p(rho1C * cost_var_factor)
  s2_bC_plus_sC <- log1p(rho0C * cost_var_factor)
  s2_sC <- s2_bC_plus_sC - s2_bC
  s2_eC <- cost_logvar - s2_bC_plus_sC
  
  # ---- 4) Effect-Cost covariance components ----
  # If E and latent log-Cost L are jointly normal, then
  # Corr(E, C) = Cov(E, L) / {sigma_E * sqrt(exp(cost_logvar)-1)}.
  # The following components preserve the requested original-scale
  # correlations at the cluster, cluster-period, and individual levels.
  s_bEC <- rho1EC * sigma_E * cost_cv
  s_sEC <- (rho0EC - rho1EC) * sigma_E * cost_cv
  s_eEC <- (rho2EC - rho0EC) * sigma_E * cost_cv
  
  # ---- 5) Joint covariance matrices for Effect and latent log-Cost ----
  Sigma_b <- matrix(c(s2_bE, s_bEC,
                      s_bEC, s2_bC), 2, 2, byrow = TRUE)
  
  Sigma_s <- matrix(c(s2_sE, s_sEC,
                      s_sEC, s2_sC), 2, 2, byrow = TRUE)
  
  Sigma_e <- matrix(c(s2_eE, s_eEC,
                      s_eEC, s2_eC), 2, 2, byrow = TRUE)
  
  check_covariance <- function(S, name, tol = 1e-10) {
    if (any(!is.finite(S))) stop(name, " contains non-finite entries.")
    eig <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
    if (min(eig) < -tol) {
      stop(name, " is not positive semidefinite; eigenvalues = ",
           paste(signif(eig, 8), collapse = ", "))
    }
  }
  
  check_covariance(Sigma_b, "Sigma_b")
  check_covariance(Sigma_s, "Sigma_s")
  check_covariance(Sigma_e, "Sigma_e")
  
  # ---- 6) Data generation ----
  datagen_cont <- function(n, m, K, cv, Sigma_b, Sigma_s, Sigma_e,
                           eff, time.eff, cost_logvar, cost_mean0) {
    
    nperiods <- length(time.eff) / K + 1
    
    if (cv > 0) {
      kappa <- 1 / cv^2
      theta <- m * cv^2
      mj <- round(rgamma(n, shape = kappa, scale = theta))
    } else {
      mj <- rep(m, n)
    }
    
    # cluster index at individual level (assuming constant size over time)
    cluster <- rep(1:n, mj * nperiods)
    
    # ---- NEW: cluster.period index + mjp (cluster sizes per period) ----
    mjp <- rep(mj, each = nperiods)                # length = n*nperiods
    cluster.period <- rep(1:(n * nperiods), mjp)   # index for (cluster,period) blocks
    
    # keep patid as in your original generator
    patid <- seq_len(n)
    temp  <- as.data.frame(cbind(patid, cluster, cluster.period))
    
    # stepped-wedge allocation matrix
    trtSeq <- matrix(0, nperiods - 1, nperiods)
    trtSeq[upper.tri(trtSeq)] <- 1
    trtSeq <- trtSeq[rep(1:nrow(trtSeq), rep(n / (nperiods - 1), (nperiods - 1))), ]
    if (sum(rep(n / (nperiods - 1), (nperiods - 1))) != n) stop("invalid randomization scheme")
    
    # time vector: concatenate cluster blocks; each period repeated mj[i] times
    for (i in seq_along(mj)) {
      if (i == 1) time <- rep(0:(nperiods - 1), each = mj[1])
      else        time <- c(time, rep(0:(nperiods - 1), each = mj[i]))
    }
    
    temp2 <- as.data.frame(cbind(temp, time))
    temp2$arm <- 0
    for (i in 1:nrow(temp2)) {
      temp2$arm[i] <- trtSeq[temp2$cluster[i], (temp2$time[i] + 1)]
    }
    
    for (i in 1:(nperiods - 1)) {
      temp2[, paste0("time.", i)] <- ifelse(temp2$time == i, 1, 0)
    }
    
    DATA <- temp2[rep(1:nrow(temp2), each = K), ]
    
    mu <- rep(0, K)
    
    # residual (individual level)
    epsilon <- MASS::mvrnorm(n = nrow(temp2), mu = mu, Sigma = Sigma_e)
    
    # cluster random effect b_i
    g <- MASS::mvrnorm(n, mu = mu, Sigma = Sigma_b)
    gamma <- g[rep(1:nrow(g), mj * nperiods), ]
    
    # ---- cluster-period random effect s_ij ----
    gp <- MASS::mvrnorm(n * nperiods, mu = mu, Sigma = Sigma_s)
    gammap <- gp[rep(1:nrow(gp), mjp), ]
    
    # time effects
    time.effect <- rep(0, K)
    for (i in 1:(nperiods - 1)) {
      time.effect <- time.effect +
        matrix(temp2[, paste0("time.", i)]) %*%
        matrix(time.eff[c(i, (i + nperiods - 1))], nrow = 1)
    }
    
    # ---- Marginal means on the analysis/original scales ----
    mean_E <- time.effect[, 1] + temp2$arm * eff[1]
    
    mean_C <- cost_mean0 + time.effect[, 2] + temp2$arm * eff[2]
    if (any(!is.finite(mean_C)) || any(mean_C <= 0)) {
      stop("All marginal cost means must be positive.")
    }
    
    # Effect remains normal.
    out1 <- mean_E + gamma[, 1] + gammap[, 1] + epsilon[, 1]
    
    # The second component is a zero-mean latent normal log-cost term.
    latent_cost <- gamma[, 2] + gammap[, 2] + epsilon[, 2]
    
    # Log-normal cost on the original monetary scale.
    # The -cost_logvar/2 correction ensures
    # E{exp(latent_cost-cost_logvar/2)} = 1.
    out2 <- mean_C * exp(latent_cost - 0.5 * cost_logvar)
    
    Y <- cbind(out1 = out1, out2 = out2)
    
    Yc    <- as.vector(t(Y))
    label <- rep(1:K, times = nrow(Y))
    full  <- data.frame(cbind(DATA, Yc, label))
    short <- cbind(temp2, Y)
    
    list(long = full, short = short, nperiods = nperiods)
  }
  
  datagen_cont(n, m, K, cv, Sigma_b, Sigma_s, Sigma_e,
               eff, time.eff, cost_logvar, cost_mean0)
}


# -----------------------------------
# 2) Design builder (LONG) for bivariate models (GEE)
# -----------------------------------
build_long_design <- function(df_long) {
  df_long$label  <- factor(df_long$label, levels = c(1, 2), labels = c("effect", "cost"))
  df_long$yL     <- df_long$Yc
  df_long$arm    <- as.numeric(df_long$arm)
  df_long$time_f <- factor(df_long$time)
  
  # FE: allow different period effects per outcome + different treat effect for effect vs cost
  fe <- yL ~ label * time_f + arm * label
  
  # two outcome-specific cluster random intercept dummies
  df_long$cons1 <- as.numeric(df_long$label == "effect")
  df_long$cons2 <- as.numeric(df_long$label == "cost")
  list(df = df_long, form_fe = fe)
}


# -----------------------------------
# 3) Common extractor for treatment contrasts
# -----------------------------------
extract_treat_contrasts <- function(beta, V, names_beta) {
  arm_idx <- which(names_beta %in% c("arm"))
  int_idx <- which(names_beta %in% c("arm:label.cost", "arm:labelcost",
                                     "label.cost:arm", "labelcost:arm"))
  if (!length(arm_idx))
    stop("The 'arm' main-effect (treatment effect for effect) was not found.")
  
  L_eff  <- rep(0, length(beta)); L_eff[arm_idx] <- 1
  L_cost <- rep(0, length(beta)); L_cost[arm_idx] <- 1
  if (length(int_idx)) L_cost[int_idx] <- 1
  
  b_cost <- as.numeric(crossprod(L_cost, beta))
  b_eff  <- as.numeric(crossprod(L_eff,  beta))
  var_cost <- as.numeric(t(L_cost) %*% V %*% L_cost)
  var_eff  <- as.numeric(t(L_eff ) %*% V %*% L_eff )
  cov_ce   <- as.numeric(t(L_cost) %*% V %*% L_eff )
  list(b_cost = b_cost, b_eff = b_eff,
       var_cost = var_cost, var_eff = var_eff, cov_ce = cov_ce)
}

# -----------------------------------
# 4A) Yang EM generalized to stepped-wedge (supports arbitrary X)
# -----------------------------------
EM.estim_Yang <- function(data, formula1, formula2,
                          maxiter = 500, epsilon = 1e-4,
                          verbose = FALSE,
                          tol_pd = 1e-8) {
  
  ## ---------------------------
  ## helper functions
  ## ---------------------------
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
  
  ## ---------------------------
  ## initialization via nlme
  ## ---------------------------
  fm1 <- tryCatch(lme(formula1, random = ~1 | cluster, data = data),
                  error = function(e) NULL)
  fm2 <- tryCatch(lme(formula2, random = ~1 | cluster, data = data),
                  error = function(e) NULL)
  if (is.null(fm1) || is.null(fm2)) {
    return(list(
      ok = FALSE,
      theta = list(zeta = NA_real_, SigmaE = NA_real_, SigmaPhi = NA_real_),
      loglik = NA_real_, iter = 0,
      Vtheta = matrix(NA_real_, 1, 1),
      X_names = character(0),
      SEcheck = "INIT_LME_FAIL"
    ))
  }
  
  # design matrix (must match EM updates)
  X <- model.matrix(formula1, data)
  X_names <- colnames(X)
  p <- ncol(X)
  
  zeta <- c(as.numeric(fixef(fm1)), as.numeric(fixef(fm2)))
  if (length(zeta) != 2 * p) {
    return(list(
      ok = FALSE,
      theta = list(zeta = zeta, SigmaE = NA_real_, SigmaPhi = NA_real_),
      loglik = NA_real_, iter = 0,
      Vtheta = matrix(NA_real_, 1, 1),
      X_names = X_names,
      SEcheck = "INIT_ZETA_LEN_MISMATCH"
    ))
  }
  
  beta1 <- zeta[1:p]
  beta2 <- zeta[(p + 1):(2 * p)]
  
  # cluster sizes
  ID <- as.numeric(factor(data$cluster))
  m  <- as.numeric(table(ID))
  n  <- length(m)
  
  # outcomes
  out1 <- all.vars(formula1)[1]
  out2 <- all.vars(formula2)[1]
  Y <- as.matrix(data[, c(out1, out2)])
  
  # init variances from nlme (diagonal start)
  s2phi1 <- as.numeric(VarCorr(fm1)[1, 1])
  s2phi2 <- as.numeric(VarCorr(fm2)[1, 1])
  s2e1   <- as.numeric(VarCorr(fm1)[2, 1])
  s2e2   <- as.numeric(VarCorr(fm2)[2, 1])
  
  s2phi1 <- ifelse(!is.finite(s2phi1) || s2phi1 <= 0, 1e-4, s2phi1)
  s2phi2 <- ifelse(!is.finite(s2phi2) || s2phi2 <= 0, 1e-4, s2phi2)
  s2e1   <- ifelse(!is.finite(s2e1)   || s2e1   <= 0, 1e-4, s2e1)
  s2e2   <- ifelse(!is.finite(s2e2)   || s2e2   <= 0, 1e-4, s2e2)
  
  SigmaPhi <- make_pd(diag(c(s2phi1, s2phi2)))
  SigmaE   <- make_pd(diag(c(s2e1, s2e2)))
  
  InvS2Phi <- chol_inv(SigmaPhi)
  InvS2E   <- chol_inv(SigmaE)
  
  ESSphi1 <- matrix(0, n, 2)
  ESSphi2 <- array(0, c(2, 2, n))
  
  ## ---------------------------
  ## loglik with the SAME parameterization as theta vector
  ## theta = c(zeta (2p), vec(SigmaPhi) (4), vec(SigmaE) (4))
  ## vec(.) is row-major byrow=TRUE
  ## ---------------------------
  loglik <- function(theta) {
    beta1 <- theta[1:p]
    beta2 <- theta[(p + 1):(2 * p)]
    idx   <- 2 * p
    
    SigmaPhi <- matrix(theta[(idx + 1):(idx + 4)], 2, 2, byrow = TRUE)
    SigmaE   <- matrix(theta[(idx + 5):(idx + 8)], 2, 2, byrow = TRUE)
    SigmaPhi <- make_pd(SigmaPhi)
    SigmaE   <- make_pd(SigmaE)
    
    InvS2E_loc <- chol_inv(SigmaE)
    
    ll <- 0
    for (j in 1:n) {
      Yj <- Y[ID == j, , drop = FALSE]
      Xj <- X[ID == j, , drop = FALSE]
      mj <- m[j]
      
      residj <- Yj - cbind(Xj %*% beta1, Xj %*% beta2)
      obs <- c(t(residj))
      
      Vj <- SigmaE + mj * SigmaPhi
      
      ldE  <- chol_logdet(SigmaE)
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
  
  theta <- c(zeta, as.numeric(SigmaPhi), as.numeric(SigmaE))
  LLold <- tryCatch(loglik(theta), error = function(e) NA_real_)
  if (!is.finite(LLold)) {
    return(list(
      ok = FALSE,
      theta = list(zeta = zeta, SigmaE = SigmaE, SigmaPhi = SigmaPhi),
      loglik = NA_real_, iter = 0,
      Vtheta = matrix(NA_real_, length(theta), length(theta)),
      X_names = X_names,
      SEcheck = "LL_INIT_FAIL"
    ))
  }
  
  ## ---------------------------
  ## EM iterations
  ## ---------------------------
  delta <- 2 * epsilon
  iter  <- 1
  ok_em <- TRUE
  
  while (iter <= maxiter && delta > epsilon) {
    
    ## ---- E step ----
    for (j in 1:n) {
      Yj <- Y[ID == j, , drop = FALSE]
      Xj <- X[ID == j, , drop = FALSE]
      mj <- m[j]
      
      residj <- Yj - cbind(Xj %*% beta1, Xj %*% beta2)
      
      Vj  <- tryCatch(chol_inv(InvS2Phi + mj * InvS2E), error = function(e) NULL)
      if (is.null(Vj) || any(!is.finite(Vj))) { ok_em <- FALSE; break }
      
      Muj <- as.numeric(Vj %*% InvS2E %*% colSums(residj))
      ESSphi1[j, ] <- Muj
      ESSphi2[, , j] <- Vj + tcrossprod(Muj)
    }
    if (!ok_em) break
    
    ## ---- M step: SigmaPhi ----
    SigmaPhi <- apply(ESSphi2, 1:2, sum) / n
    SigmaPhi <- make_pd(SigmaPhi)
    InvS2Phi <- chol_inv(SigmaPhi)
    
    ## ---- M step: zeta ----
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
    
    ## ---- M step: SigmaE ----
    re <- Y - cbind(X %*% beta1, X %*% beta2)
    rss <- crossprod(re) +
      rowSums(sweep(ESSphi2, 3, m, "*"), dims = 2) -
      crossprod(ESSphi1, rowsum(re, ID)) -
      crossprod(rowsum(re, ID), ESSphi1)
    
    SigmaE <- rss / sum(m)
    SigmaE <- make_pd(SigmaE)
    InvS2E <- chol_inv(SigmaE)
    
    ## ---- convergence ----
    theta <- c(zeta, as.numeric(SigmaPhi), as.numeric(SigmaE))
    LLnew <- tryCatch(loglik(theta), error = function(e) NA_real_)
    if (!is.finite(LLnew)) { ok_em <- FALSE; break }
    
    delta <- abs(LLnew - LLold)
    LLold <- LLnew
    
    if (verbose) cat("iter =", iter, "logLik =", LLnew, "delta =", delta, "\n")
    iter <- iter + 1
  }
  
  ## ---------------------------
  ## Hessian-based Vtheta
  ## ---------------------------
  thetah_final <- c(zeta, as.numeric(SigmaPhi), as.numeric(SigmaE))
  Vtheta <- matrix(NA_real_, length(thetah_final), length(thetah_final))
  SEcheck <- "SKIPPED"
  
  if (requireNamespace("numDeriv", quietly = TRUE)) {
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

fit_em_yang_once <- function(dat_short, lambda = 1000, alpha = 0.05,
                             maxiter = 500, epsilon = 1e-4) {
  
  dat <- dat_short
  dat$cluster <- factor(dat$cluster)
  
  # robust arm handling (avoid factor->1/2)
  if (is.factor(dat$arm)) dat$arm <- as.character(dat$arm)
  dat$arm <- as.numeric(dat$arm)
  
  # rebuild time dummies: time.1..time.tmax
  tmax <- max(dat$time)
  for (i in 1:tmax) dat[[paste0("time.", i)]] <- as.integer(dat$time == i)
  
  fe_rhs <- paste(c("arm", paste0("time.", 1:tmax)), collapse = " + ")
  form1  <- as.formula(paste("out1 ~", fe_rhs))
  form2  <- as.formula(paste("out2 ~", fe_rhs))
  
  em <- tryCatch(
    EM.estim_Yang(dat, form1, form2, maxiter = maxiter, epsilon = epsilon, verbose = FALSE),
    error = function(e) NULL
  )
  if (is.null(em) || is.null(em$theta$zeta) || any(!is.finite(em$theta$zeta))) {
    return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  }
  
  X_names <- em$X_names
  p <- length(X_names)
  
  if (p <= 0) {
    return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  }
  
  arm_idx <- which(X_names == "arm")
  if (length(arm_idx) != 1L) {
    warning("Yang EM: 'arm' not found uniquely in X columns.")
    return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  }
  
  zeta <- as.numeric(em$theta$zeta)
  if (length(zeta) != 2 * p) {
    return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  }
  
  beta1 <- zeta[1:p]
  beta2 <- zeta[(p + 1):(2 * p)]
  
  dE <- as.numeric(beta1[arm_idx])
  dC <- as.numeric(beta2[arm_idx])
  
  inb <- lambda * dE - dC
  
  # Need Vtheta for SE
  Vtheta <- em$Vtheta
  if (is.null(Vtheta) || any(!is.finite(Vtheta)) || any(dim(Vtheta) < 2 * p)) {
    return(c(inb = inb, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  }
  
  idx1 <- 1:p
  idx2 <- (p + 1):(2 * p)
  
  V11 <- Vtheta[idx1, idx1, drop = FALSE]
  V22 <- Vtheta[idx2, idx2, drop = FALSE]
  V12 <- Vtheta[idx1, idx2, drop = FALSE]
  
  vE  <- as.numeric(V11[arm_idx, arm_idx])
  vC  <- as.numeric(V22[arm_idx, arm_idx])
  cEC <- as.numeric(V12[arm_idx, arm_idx])
  
  var_inb <- lambda^2 * vE + vC - 2 * lambda * cEC
  se <- sqrt(pmax(var_inb, 0))
  
  z <- qnorm(1 - alpha / 2)
  c(inb = inb, se = se, ci_l = inb - z * se, ci_u = inb + z * se)
}





# 4B) Kendra EM-MLM — EM with optional Hessian-based SE
# =========================================================
#  EM.estim_cluster_cp()  (Balanced Nested Exchangeable)
#  - Random effects: (1|cluster) + (1|cluster.period)
#  - Balanced assumption: every cluster has same #periods (t)
#    and every cluster-period has same size (N)
# =========================================================

suppressPackageStartupMessages({
  library(lme4)
  library(Matrix)
  library(numDeriv)
})

# ---- helper: sparse block-diagonal from list of same-size dense matrices ----
bdiag_dense <- function(lmat) {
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

EM.estim_cluster_cp <- function(data, fm1, fm2, cluster, cluster.period,
                                maxiter = 500, epsilon = 1e-4, verbose = FALSE) {
  
  K <- 2L
  
  # -------------------------
  # Fixed effects / design
  # -------------------------
  beta1 <- as.numeric(fixef(fm1))
  beta2 <- as.numeric(fixef(fm2))
  if (length(beta1) != length(beta2)) stop("fm1 and fm2 must have same FE length.")
  nvar <- length(beta1)
  
  X <- lme4::getME(fm1, "X")
  colnames(X) <- names(fixef(fm1))
  
  Y <- cbind(model.response(model.frame(fm1)),
             model.response(model.frame(fm2)))
  
  if (nrow(X) != nrow(Y)) stop("X and Y row counts mismatch.")
  if (nrow(X) != nrow(data)) stop("data rows must match model frame rows. Fit fm1/fm2 on the same data.")
  
  # -------------------------
  # IDs (global factor-level ordering matters)
  # -------------------------
  ID  <- as.integer(as.factor(data[[cluster]]))
  IDp <- as.integer(as.factor(data[[cluster.period]]))
  n   <- length(unique(ID))
  np  <- length(unique(IDp))
  
  m  <- as.integer(table(ID))    # per-cluster sizes
  mp <- as.integer(table(IDp))   # per cluster-period sizes
  
  if (sum(m)  != nrow(X)) stop("sum(m) != nrow(X)")
  if (sum(mp) != nrow(X)) stop("sum(mp) != nrow(X)")
  
  X_by_cluster <- split(seq_len(nrow(X)), ID)
  
  # -------------------------
  # BALANCED CHECKS
  # -------------------------
  cp_table <- table(ID, IDp)
  
  t_by_cluster <- rowSums(cp_table > 0)
  t_unique <- unique(as.integer(t_by_cluster))
  if (length(t_unique) != 1L) stop("Not balanced: clusters have different #periods.")
  t_bal <- t_unique[1]
  
  cp_counts <- cp_table[cp_table > 0]
  N_unique <- unique(as.integer(cp_counts))
  if (length(N_unique) != 1L) stop("Not balanced: cluster-period sizes are not identical.")
  N_bal <- N_unique[1]
  
  m_by_cluster <- as.integer(rowSums(cp_table))
  if (any(m_by_cluster != t_bal * N_bal)) stop("Not balanced: cluster total sizes inconsistent with t*N.")
  
  # For each cluster j: global cluster.period levels present + local mapping
  cp_levels_by_cluster <- vector("list", n)
  per_local_by_cluster <- vector("list", n)
  
  for (j in seq_len(n)) {
    idx <- X_by_cluster[[j]]
    cp_ids <- IDp[idx]
    cp_levels <- unique(cp_ids)
    if (length(cp_levels) != t_bal) stop("Not balanced: a cluster does not have exactly t periods.")
    cp_levels_by_cluster[[j]] <- cp_levels
    per_local_by_cluster[[j]] <- match(cp_ids, cp_levels)
  }
  
  # -------------------------
  # Initialize variance comps from lmer VarCorr
  # -------------------------
  vc1 <- as.data.frame(VarCorr(fm1))
  vc2 <- as.data.frame(VarCorr(fm2))
  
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
    per_local <- per_local_by_cluster[[j]]
    
    q <- (1 + t_bal) * K
    Zjj <- Matrix(0, nrow = mj * K, ncol = q, sparse = TRUE)
    
    for (r in seq_len(mj)) {
      row_block <- ((r - 1) * K + 1):((r - 1) * K + K)
      
      # cluster RE
      Zjj[row_block, 1:K] <- Diagonal(K)
      
      # period RE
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
    t_j <- t_bal
    N   <- N_bal
    
    for (j in seq_len(n)) {
      idx <- X_by_cluster[[j]]
      Yj <- Y[idx, , drop = FALSE]
      Xj <- X[idx, , drop = FALSE]
      
      residj <- Yj - cbind(Xj %*% beta1, Xj %*% beta2)
      obs <- as.numeric(t(residj))
      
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
    
    # ---- REBUILD ESS containers each iteration (prevents dim corruption) ----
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
      yvec <- as.numeric(t(residj))  # length mj*K
      
      Zjj <- Zjj_list[[j]]
      
      # InvG = blockdiag(InvS2Phi, InvS2Psi,...,InvS2Psi)
      InvG <- bdiag_dense(c(list(InvS2Phi), rep(list(InvS2Psi), t_bal)))
      InvR <- kronecker(Diagonal(mj), InvS2E)
      
      A   <- as.matrix(InvG + t(Zjj) %*% InvR %*% Zjj)
      
      # Vj: force base matrix
      Vj  <- scmSpillover::safe_solve(A, tol = 1e-10)
      Vj  <- as.matrix(Vj)
      
      # Muj: force base numeric vector (length q)
      Muj <- Vj %*% as.matrix(t(Zjj) %*% InvR %*% yvec)
      Muj <- as.numeric(Muj)
      
      # Nuj: force base matrix q×q
      Nuj <- Vj + tcrossprod(Muj)
      Nuj <- as.matrix(Nuj)
      
      # guard (now robust)
      q <- (1 + t_bal) * K
      if (any(dim(Nuj) != c(q, q))) {
        stop("Nuj dim wrong at cluster j=", j,
             " dim=", paste(dim(Nuj), collapse = ","),
             " expected=", paste(c(q, q), collapse = ","))
      }
      
      # cluster b_j
      ESSphi1[j, ]    <- Muj[1:K]
      ESSphi2[,, j]   <- Nuj[1:K, 1:K, drop = FALSE]
      
      # cluster-period s_{jp} (store by GLOBAL cp level; accumulate for robustness)
      cp_levels <- cp_levels_by_cluster[[j]]  # integer-coded 1..np
      for (p_loc in seq_len(t_bal)) {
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
    
    # ---- M-step: SigmaPhi, SigmaPsi ----
    SigmaPhi <- apply(ESSphi2, 1:2, sum) / n
    SigmaPhi <- (SigmaPhi + t(SigmaPhi)) / 2
    InvS2Phi <- scmSpillover::safe_solve(SigmaPhi, tol = 1e-10)
    
    SigmaPsi <- apply(ESSpsi2, 1:2, sum) / np
    SigmaPsi <- (SigmaPsi + t(SigmaPsi)) / 2
    InvS2Psi <- scmSpillover::safe_solve(SigmaPsi, tol = 1e-10)
    
    # ---- M-step: zeta ----
    XXt   <- crossprod(X)
    Vzeta <- scmSpillover::safe_solve(kronecker(InvS2E, XXt), tol = 1e-10)
    
    rz1 <- crossprod(X, Y[, 1] - ESSphi1[ID, 1] - ESSpsi1[IDp, 1])
    rz2 <- crossprod(X, Y[, 2] - ESSphi1[ID, 2] - ESSpsi1[IDp, 2])
    
    zeta <- Vzeta %*% rbind(InvS2E[1, 1] * rz1 + InvS2E[1, 2] * rz2,
                            InvS2E[2, 1] * rz1 + InvS2E[2, 2] * rz2)
    zeta  <- as.numeric(zeta)
    beta1 <- zeta[1:nvar]
    beta2 <- zeta[(nvar + 1):(2 * nvar)]
    
    # ---- M-step: SigmaE ----
    re <- Y - cbind(X %*% beta1, X %*% beta2)
    
    # weights aligned with global ordering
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
    
    # ---- Convergence ----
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
    balanced = list(t = t_bal, N = N_bal)
  )
}


em_inb_from_fit <- function(em_fit, fm1, lambda, z = qnorm(0.975)) {
  stopifnot(!is.null(em_fit$theta$zeta), !is.null(em_fit$Vtheta))
  zeta   <- em_fit$theta$zeta
  Vtheta <- em_fit$Vtheta
  
  nvar <- length(fixef(fm1))
  if (any(dim(Vtheta) < 2*nvar)) {
    return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  }
  idx1 <- 1:nvar
  idx2 <- (nvar+1):(2*nvar)
  
  arm_idx <- which(names(fixef(fm1)) == "arm")
  if (length(arm_idx) != 1L) stop("Unique 'arm' coefficient not found.")
  
  beta1 <- zeta[idx1]
  beta2 <- zeta[idx2]
  V11 <- Vtheta[idx1, idx1, drop = FALSE]
  V22 <- Vtheta[idx2, idx2, drop = FALSE]
  V12 <- Vtheta[idx1, idx2, drop = FALSE]
  
  dE  <- as.numeric(beta1[arm_idx])
  dC  <- as.numeric(beta2[arm_idx])
  vE  <- as.numeric(V11[arm_idx, arm_idx])
  vC  <- as.numeric(V22[arm_idx, arm_idx])
  cEC <- as.numeric(V12[arm_idx, arm_idx])
  
  inb <- lambda * dE - dC
  var <- lambda^2 * vE + vC - 2 * lambda * cEC
  se  <- sqrt(pmax(var, 0))
  c(inb = inb, se = se, ci_l = inb - z * se, ci_u = inb + z * se)
}

# ---- Wrapper ----
fit_em_kendra_once <- function(dat_short, lambda = 1000, alpha = 0.05) {
  dat <- dat_short
  
  # factors (IMPORTANT: keep factor level order stable)
  dat$cluster <- factor(dat$cluster)
  #dat$cluster.period <- factor(dat$cluster.period)
  dat$cluster.period <- interaction(dat$cluster, dat$time, drop = TRUE)
  
  # sort (ok with nested cp IDs)
  dat <- dat[order(dat$cluster, dat$time, dat$cluster.period), ]
  rownames(dat) <- NULL
  
  # fixed effects dummies
  tmax <- max(dat$time)
  for (i in 1:tmax) dat[[paste0("time.", i)]] <- as.integer(dat$time == i)
  dat$arm <- as.integer(dat$arm)
  
  fe_rhs <- paste(c("arm", paste0("time.", 1:tmax)), collapse = " + ")
  
  # Nested exchangeable RE: add (1|cluster.period)
  form1 <- as.formula(paste("out1 ~", fe_rhs, "+ (1|cluster) + (1|cluster.period)"))
  form2 <- as.formula(paste("out2 ~", fe_rhs, "+ (1|cluster) + (1|cluster.period)"))
  
  fm1 <- suppressWarnings(lmer(form1, data = dat, REML = FALSE))
  fm2 <- suppressWarnings(lmer(form2, data = dat, REML = FALSE))
  
  em_fit <- EM.estim_cluster_cp(
    data = dat,
    fm1 = fm1, fm2 = fm2,
    cluster = "cluster",
    cluster.period = "cluster.period",
    maxiter = 500, epsilon = 1e-4, verbose = FALSE
  )
  
  em_inb_from_fit(em_fit, fm1, lambda = lambda, z = qnorm(1 - alpha/2))
}


# -----------------------------------
# 4C) GEE (CR3 robust)
# -----------------------------------
fit_gee_ind_cr3 <- function(df_long, form_fe) {
  
  gee <- tryCatch(
    geeglm(form_fe,
           id = df_long$cluster,
           data = df_long,
           family = gaussian(),
           corstr = "independence"),
    error = function(e) NULL
  )
  if (is.null(gee)) return(NULL)
  
  V <- tryCatch(
    vcovCR(gee, cluster = df_long$cluster, type = "CR3"),
    error = function(e) NULL
    #error = function(e) tryCatch(vcovCL(gee, cluster = df_long$cluster),
    #                             error = function(e2) NULL)
  )
  if (is.null(V)) return(NULL)
  
  beta <- coef(gee); nm <- names(beta)
  extract_treat_contrasts(beta, V, nm)
}

fit_gee_exch_cr3 <- function(df_long, form_fe) {
  
  gee <- tryCatch(
    geeglm(form_fe,
           id = df_long$cluster,
           data = df_long,
           family = gaussian(),
           corstr = "exchangeable"),
    error = function(e) NULL
  )
  if (is.null(gee)) return(NULL)
  
  V <- tryCatch(
    vcovCR(gee, cluster = df_long$cluster, type = "CR3"),
    error = function(e) NULL
    #error = function(e) tryCatch(vcovCL(gee, cluster = df_long$cluster),
    #                             error = function(e2) NULL)
  )
  if (is.null(V)) return(NULL)
  
  beta <- coef(gee); nm <- names(beta)
  extract_treat_contrasts(beta, V, nm)
}



# -----------------------------------
# 5) Two-Stage Bootstrap (TSB) — No-Shrink (BCa)
# -----------------------------------
build_design_tsb <- function(df_long) {
  
  if (is.numeric(df_long$label) || is.integer(df_long$label)) {
    df_long$label <- factor(df_long$label, levels = c(1, 2), labels = c("effect", "cost"))
  } else {
    df_long$label <- factor(as.character(df_long$label), levels = c("effect", "cost"))
  }
  
  if (!("yL" %in% names(df_long))) {
    if ("Yc" %in% names(df_long)) {
      df_long$yL <- df_long$Yc
    } else {
      stop("TSB: Input data must contain 'yL' or 'Yc' column.")
    }
  }
  
  df_long$arm  <- as.numeric(df_long$arm)
  df_long$time <- as.numeric(df_long$time)
  
  # robust obsid build: pair adjacent rows within each (cluster,time)
  grp <- interaction(df_long$cluster, df_long$time, drop = TRUE)
  pos_in_grp <- ave(seq_len(nrow(df_long)), grp, FUN = seq_along)
  pair_id <- ceiling(pos_in_grp / 2)
  df_long$obsid <- interaction(grp, pair_id, drop = TRUE)
  
  tab_counts <- table(df_long$obsid)
  if (any(tab_counts != 2L)) {
    warning("TSB: Some obsids do not have exactly 2 rows. Check input data sorting.")
  }
  
  list(df = df_long)
}

fit_fe_inb_tsb <- function(df_long, lambda) {
  
  df <- df_long
  
  if (is.numeric(df$label) || is.integer(df$label)) {
    df$label <- factor(df$label, levels = c(1, 2), labels = c("effect", "cost"))
  } else {
    df$label <- factor(as.character(df$label), levels = c("effect", "cost"))
  }
  
  if (!("yL" %in% names(df))) {
    if ("Yc" %in% names(df)) df$yL <- df$Yc else stop("TSB: need yL or Yc")
  }
  
  df$arm    <- as.numeric(df$arm)
  df$time_f <- factor(df$time)
  
  X <- model.matrix(~ label * time_f + arm * label, data = df)
  y <- as.numeric(df$yL)
  
  keep <- is.finite(y) & (rowSums(!is.finite(X)) == 0)
  if (!all(keep)) {
    y <- y[keep]
    X <- X[keep, , drop = FALSE]
  }
  
  if (nrow(X) < ncol(X)) return(NULL)
  
  fit <- tryCatch(lm.fit(X, y), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  
  beta <- fit$coefficients
  nm   <- colnames(X)
  
  arm_idx <- which(nm == "arm")
  if (length(arm_idx) != 1L) return(NULL)
  
  int_idx <- which(grepl("^arm:label.*cost$|^label.*cost:arm$", nm))
  
  dE <- as.numeric(beta[arm_idx])
  dC <- as.numeric(beta[arm_idx] + if (length(int_idx) >= 1L) beta[int_idx[1]] else 0)
  
  inb <- lambda * dE - dC
  if (!is.finite(inb)) return(NULL)
  
  list(inb = inb, dE = dE, dC = dC)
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
    p <- pnorm(z0 + (z0 + z) / denom)
    p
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

TSB_no_shrink_BCa <- function(df_long, lambda, R = 200, conf = 0.95, seed = NULL,
                              relabel_clusters = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  
  plug <- fit_fe_inb_tsb(df_long, lambda)
  if (is.null(plug)) return(list(ok = FALSE))
  inb_plugin <- plug$inb
  
  boot_vals <- numeric(R)
  for (r in seq_len(R)) {
    df_b <- bootstrap_two_stage_noshrink(df_long, relabel_clusters)
    fb   <- fit_fe_inb_tsb(df_b, lambda)
    boot_vals[r] <- if (is.null(fb)) NA_real_ else fb$inb
  }
  boot_vals <- boot_vals[is.finite(boot_vals)]
  if (length(boot_vals) < 10) return(list(ok = FALSE))
  
  se   <- stats::sd(boot_vals)
  jack <- jackknife_inb_by_cluster_fe_tsb(df_long, lambda)
  ci   <- bca_ci_tsb(boot_vals, inb_plugin, jack, conf)
  
  list(ok = TRUE, inb = inb_plugin, se = se, ci_bca = ci, boot_vals = boot_vals)
}

fit_tsb_noshrink_once <- function(df_long, lambda = 1000, alpha = 0.05,
                                  R_boot = 200, seed = NULL,
                                  relabel_clusters = TRUE) {
  bd <- build_design_tsb(df_long)
  res <- TSB_no_shrink_BCa(bd$df, lambda, R = R_boot, conf = (1 - alpha), seed = seed,
                           relabel_clusters = relabel_clusters)
  
  if (!isTRUE(res$ok)) return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  c(inb = res$inb, se = res$se, ci_l = res$ci_bca[1], ci_u = res$ci_bca[2])
}


# -----------------------------------
# 5B) Two-Stage Bootstrap (TSB) — No-Shrink (BCa) [Period-Preserving Stage 2]
# -----------------------------------
bootstrap_two_stage_noshrink_by_period <- function(df_long, relabel_clusters = TRUE) {
  clusters <- sort(unique(df_long$cluster))
  picked   <- sample(clusters, length(clusters), replace = TRUE)
  
  out_list <- vector("list", length(picked))
  
  for (b in seq_along(picked)) {
    cj <- picked[b]
    di <- df_long[df_long$cluster == cj, , drop = FALSE]
    if (!nrow(di)) next
    
    # Relabel cluster to avoid ID collisions if cluster sampled multiple times
    new_cluster <- if (relabel_clusters) paste0(as.character(cj), "_b", b) else as.character(cj)
    di$cluster <- new_cluster
    
    # Preserve period structure: resample obsid within EACH period separately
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
        
        # Relabel obsid to ensure uniqueness across boot sample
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

TSB_no_shrink_BCa_by_period <- function(df_long, lambda, R = 200, conf = 0.95, seed = NULL,
                                        relabel_clusters = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  
  plug <- fit_fe_inb_tsb(df_long, lambda)
  if (is.null(plug)) return(list(ok = FALSE))
  inb_plugin <- plug$inb
  
  boot_vals <- numeric(R)
  for (r in seq_len(R)) {
    df_b <- bootstrap_two_stage_noshrink_by_period(df_long, relabel_clusters)
    fb   <- fit_fe_inb_tsb(df_b, lambda)
    boot_vals[r] <- if (is.null(fb)) NA_real_ else fb$inb
  }
  
  boot_vals <- boot_vals[is.finite(boot_vals)]
  if (length(boot_vals) < 10) return(list(ok = FALSE))
  
  se   <- stats::sd(boot_vals)
  jack <- jackknife_inb_by_cluster_fe_tsb(df_long, lambda)  # same cluster-level jackknife
  ci   <- bca_ci_tsb(boot_vals, inb_plugin, jack, conf)
  
  list(ok = TRUE, inb = inb_plugin, se = se, ci_bca = ci, boot_vals = boot_vals)
}

fit_tsb_noshrink_by_period_once <- function(df_long, lambda = 1000, alpha = 0.05,
                                            R_boot = 200, seed = NULL,
                                            relabel_clusters = TRUE) {
  bd <- build_design_tsb(df_long)
  res <- TSB_no_shrink_BCa_by_period(bd$df, lambda, R = R_boot, conf = (1 - alpha), seed = seed,
                                     relabel_clusters = relabel_clusters)
  
  if (!isTRUE(res$ok)) return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  c(inb = res$inb, se = res$se, ci_l = res$ci_bca[1], ci_u = res$ci_bca[2])
}


# -----------------------------------
# 6) INB composer for GEE outputs
# -----------------------------------
to_inb <- function(ext, lambda, alpha = 0.05) {
  if (is.null(ext)) return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  inb <- lambda * ext$b_eff - ext$b_cost
  se  <- sqrt(pmax(lambda^2 * ext$var_eff + ext$var_cost - 2 * lambda * ext$cov_ce, 0))
  z   <- qnorm(1 - alpha/2)
  c(inb = inb, se = se, ci_l = inb - z * se, ci_u = inb + z * se)
}

# -----------------------------------
# 7) Single replicate: run 5 models
# -----------------------------------
eval_five_models_once <- function(dat, lambda = 1000, alpha = 0.05,
                                  R_boot_tsb = 200, seed_tsb = NULL) {
  bd <- build_long_design(dat$long)
  
  # 1) EM-MLM (Kendra)
  inb_em_kendra <- fit_em_kendra_once(dat$short, lambda = lambda, alpha = alpha)
  
  # 2) EM-MLM (Yang generalized)
  inb_em_yang <- fit_em_yang_once(dat$short, lambda = lambda, alpha = alpha)
  
  # 3) GEE_ind (CR3)
  g_ind  <- fit_gee_ind_cr3(bd$df, bd$form_fe)
  inb_gi <- to_inb(g_ind, lambda, alpha)
  
  # 4) GEE_exch (CR3)
  g_exc  <- fit_gee_exch_cr3(bd$df, bd$form_fe)
  inb_ge <- to_inb(g_exc, lambda, alpha)
  
  # 5) TSB no-shrink (BCa) — original (Stage2 pools across periods)
  inb_tsb_ns <- fit_tsb_noshrink_once(dat$long, lambda = lambda, alpha = alpha,
                                      R_boot = R_boot_tsb,
                                      seed = seed_tsb,
                                      relabel_clusters = TRUE)
  
  # 6) TSB no-shrink (BCa) — period-preserving Stage2 (within (cluster,period))
  inb_tsb_ns_p <- fit_tsb_noshrink_by_period_once(dat$long, lambda = lambda, alpha = alpha,
                                                  R_boot = R_boot_tsb,
                                                  seed = seed_tsb,
                                                  relabel_clusters = TRUE)
  
  rbind(
    data.frame(model = "LMM-NE",            t(inb_em_kendra)),
    data.frame(model = "LMM-EXCH",              t(inb_em_yang)),
    data.frame(model = "GEE-IND",              t(inb_gi)),
    data.frame(model = "GEE-EXCH",             t(inb_ge)),
    data.frame(model = "TSB",        t(inb_tsb_ns)),
    data.frame(model = "TSB-PP", t(inb_tsb_ns_p))
  )
}

# -----------------------------------
# 8) Chunk simulation indexes for this task
# -----------------------------------
all_ids <- seq_len(NSIM_TOT)
my_ids <- all_ids[((all_ids - 1) %% TASK_CNT + 1) == TASK_ID]

cat(sprintf("[INFO] Task %d handles %d replicates (%d..%d subset).\n",
            TASK_ID, length(my_ids), min(my_ids), max(my_ids)))

MODEL_NAMES <- c(
  "LMM-NE",
  "LMM-EXCH",
  "GEE-IND",
  "GEE-EXCH",
  "TSB",
  "TSB-PP"
)


# -----------------------------------
# 9) Main scenario: Scenario 3
#    Nested exchangeable + log-normal skewed Cost + normal Effect
# -----------------------------------
COST_LOGVAR <- 0.5
COST_CV <- sqrt(expm1(COST_LOGVAR))
COST_REFERENCE_SD <- 1 / 0.025
COST_MEAN0 <- COST_REFERENCE_SD / COST_CV

# COST_LOGVAR=0.5 gives:
# Cost CV       = sqrt(exp(0.5)-1) = 0.8054
# Cost skewness = {exp(0.5)+2}*sqrt(exp(0.5)-1) = 2.9388
# COST_MEAN0 is chosen so the baseline/control-period marginal cost SD is 40.
datagen_args <- list(
  n = 16,           # I=16 clusters
  m = 50,           # K=50 individuals/cluster-period
  r = 0.025,        # reference sigma_C=1/r=40; lambda*r=25
  
  rho0E = 0.05,     # within-period Effect ICC
  rho1E = 0.025,    # CAC*rho0E=0.5*0.05=0.025
  
  rho0C = 0.05,     # original-scale within-period Cost ICC
  rho1C = 0.025,    # original-scale between-period Cost ICC; CAC=0.5
  
  rho0EC = 0.025,   # within-period Effect-Cost correlation
  rho1EC = 0.0125,  # between-period Effect-Cost correlation; CAC=0.5
  rho2EC = 0.5,     # individual-level marginal Effect-Cost correlation
  
  eff = c(
    0.5,            # original-scale incremental Effect
    20               # original-scale incremental mean Cost
  ),                 # true INMB=1000*0.5-20=480
  
  time.eff = c(
    0.0625, 0.1250, 0.1875, 0.2500, # Effect: 0.25*1*(j-1)/4
    2.5000, 5.0000, 7.5000, 10.0000 # Cost mean: 0.25*40*(j-1)/4
  ),                                  # length=8, so J=8/2+1=5
  
  cost_logvar = COST_LOGVAR,
  cost_mean0 = COST_MEAN0
)

cat(sprintf("[INFO] Scenario 3 Cost DGP | logvar=%.3f | CV=%.4f | baseline mean=%.4f | baseline SD=%.1f | skewness=%.4f\n",
            COST_LOGVAR,
            COST_CV,
            COST_MEAN0,
            COST_MEAN0 * COST_CV,
            (exp(COST_LOGVAR) + 2) * sqrt(expm1(COST_LOGVAR))))

inb_true <- LAMBDA * datagen_args$eff[1] - datagen_args$eff[2] # 1000*0.5-20=480

# =========================================================
# 9B) Validate Scenario 3 outcome distributions
# Validation uses the baseline control period (time=0, arm=0)
# so that observations share the same marginal mean. Pooling all
# treatment and period groups would produce a mixture distribution.
# =========================================================

VALIDATE_DGP <- as.integer(
  get_arg_num("--validate_dgp", 0)
) == 1L

VALIDATE_REPS <- as.integer(
  get_arg_num("--validate_reps", 500)
)

VALIDATION_DIR <- get_arg_str(
  "--validation_dir",
  file.path(OUT_DIR, "dgp_validation")
)


# -------------------------------
# Sample skewness
# -------------------------------
sample_skewness <- function(x) {
  
  x <- x[is.finite(x)]
  n <- length(x)
  
  if (n < 3L) {
    return(NA_real_)
  }
  
  xbar <- mean(x)
  s <- stats::sd(x)
  
  if (!is.finite(s) || s == 0) {
    return(0)
  }
  
  n / ((n - 1) * (n - 2)) *
    sum(((x - xbar) / s)^3)
}


if (VALIDATE_DGP) {
  
  dir.create(
    VALIDATION_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  cat("\n")
  cat("============================================\n")
  cat("Validating Scenario 3 data generation\n")
  cat("============================================\n")
  cat("Number of validation datasets:", VALIDATE_REPS, "\n")
  cat("Validation output directory:", VALIDATION_DIR, "\n\n")
  
  # Number of periods
  nperiods <-
    length(datagen_args$time.eff) / 2 + 1L
  
  # Period-specific fixed effects
  effect_period_effect <- c(
    0,
    datagen_args$time.eff[
      seq_len(nperiods - 1L)
    ]
  )
  
  cost_period_effect <- c(
    0,
    datagen_args$time.eff[
      nperiods:(2L * (nperiods - 1L))
    ]
  )
  
  validation_data <- vector(
    mode = "list",
    length = VALIDATE_REPS
  )
  
  for (b in seq_len(VALIDATE_REPS)) {
    
    # Use a reproducible validation seed
    set.seed(SEED0 + 100000L + b)
    
    sim_dat <- do.call(
      datagen,
      datagen_args
    )$short
    
    # Reconstruct the target marginal Effect mean
    mean_E <-
      effect_period_effect[sim_dat$time + 1L] +
      sim_dat$arm * datagen_args$eff[1]
    
    # Reconstruct the target marginal Cost mean
    mean_C <-
      datagen_args$cost_mean0 +
      cost_period_effect[sim_dat$time + 1L] +
      sim_dat$arm * datagen_args$eff[2]
    
    # Use the baseline control period so all observations
    # have the same marginal Effect and Cost means.
    baseline_index <-
      sim_dat$time == 0 &
      sim_dat$arm == 0
    
    validation_data[[b]] <- data.frame(
      replicate = b,
      
      effect =
        sim_dat$out1[baseline_index],
      
      cost =
        sim_dat$out2[baseline_index],
      
      # Removes the fixed Effect mean.
      # This should be normally distributed with mean 0 and SD 1.
      centered_effect =
        sim_dat$out1[baseline_index] -
        mean_E[baseline_index],
      
      # Under the code:
      # log(Cost / mean_C) = latent_cost - cost_logvar/2
      #
      # This should be normally distributed with:
      # mean = -cost_logvar/2
      # variance = cost_logvar
      centered_log_cost =
        log(
          sim_dat$out2[baseline_index] /
            mean_C[baseline_index]
        )
    )
  }
  
  validation_data <- do.call(
    rbind,
    validation_data
  )
  
  rownames(validation_data) <- NULL
  
  
  # =====================================================
  # Theoretical distribution quantities
  # =====================================================
  
  theoretical_cost_mean <-
    datagen_args$cost_mean0
  
  theoretical_cost_sd <-
    theoretical_cost_mean *
    sqrt(expm1(datagen_args$cost_logvar))
  
  theoretical_cost_median <-
    theoretical_cost_mean *
    exp(-0.5 * datagen_args$cost_logvar)
  
  theoretical_cost_skewness <-
    (
      exp(datagen_args$cost_logvar) + 2
    ) *
    sqrt(expm1(datagen_args$cost_logvar))
  
  theoretical_logcost_mean <-
    -0.5 * datagen_args$cost_logvar
  
  theoretical_logcost_sd <-
    sqrt(datagen_args$cost_logvar)
  
  
  # =====================================================
  # Empirical summary
  # =====================================================
  
  validation_summary <- data.frame(
    outcome = c(
      "Centered Effect",
      "Original-scale Cost",
      "Centered log-Cost"
    ),
    
    theoretical_mean = c(
      0,
      theoretical_cost_mean,
      theoretical_logcost_mean
    ),
    
    empirical_mean = c(
      mean(validation_data$centered_effect),
      mean(validation_data$cost),
      mean(validation_data$centered_log_cost)
    ),
    
    theoretical_sd = c(
      1,
      theoretical_cost_sd,
      theoretical_logcost_sd
    ),
    
    empirical_sd = c(
      sd(validation_data$centered_effect),
      sd(validation_data$cost),
      sd(validation_data$centered_log_cost)
    ),
    
    theoretical_median = c(
      0,
      theoretical_cost_median,
      theoretical_logcost_mean
    ),
    
    empirical_median = c(
      median(validation_data$centered_effect),
      median(validation_data$cost),
      median(validation_data$centered_log_cost)
    ),
    
    theoretical_skewness = c(
      0,
      theoretical_cost_skewness,
      0
    ),
    
    empirical_skewness = c(
      sample_skewness(
        validation_data$centered_effect
      ),
      sample_skewness(
        validation_data$cost
      ),
      sample_skewness(
        validation_data$centered_log_cost
      )
    )
  )
  
  cat("Distribution validation summary:\n\n")
  
  validation_summary_print <- validation_summary
  
  numeric_cols <- vapply(
    validation_summary_print,
    is.numeric,
    logical(1)
  )
  
  validation_summary_print[numeric_cols] <- lapply(
    validation_summary_print[numeric_cols],
    round,
    digits = 4
  )
  
  print(
    validation_summary_print,
    row.names = FALSE
  )
  
  # =====================================================
  # Automatic checks
  # =====================================================
  
  validation_checks <- data.frame(
    check = c(
      "All generated costs are positive",
      "Cost skewness is positive",
      "Cost mean exceeds cost median",
      "Centered Effect skewness is close to zero",
      "Centered log-Cost skewness is close to zero",
      "Centered log-Cost mean is close to -logvar/2",
      "Centered log-Cost SD is close to sqrt(logvar)"
    ),
    
    result = c(
      all(validation_data$cost > 0),
      
      sample_skewness(validation_data$cost) > 1,
      
      mean(validation_data$cost) >
        median(validation_data$cost),
      
      abs(
        sample_skewness(
          validation_data$centered_effect
        )
      ) < 0.10,
      
      abs(
        sample_skewness(
          validation_data$centered_log_cost
        )
      ) < 0.10,
      
      abs(
        mean(validation_data$centered_log_cost) -
          theoretical_logcost_mean
      ) < 0.05,
      
      abs(
        sd(validation_data$centered_log_cost) -
          theoretical_logcost_sd
      ) < 0.05
    )
  )
  
  cat("\nAutomatic checks:\n\n")
  print(validation_checks, row.names = FALSE)
  
  
  # =====================================================
  # Save numerical summaries
  # =====================================================
  
  write.csv(
    validation_summary,
    file = file.path(
      VALIDATION_DIR,
      "scenario3_distribution_summary.csv"
    ),
    row.names = FALSE
  )
  
  write.csv(
    validation_checks,
    file = file.path(
      VALIDATION_DIR,
      "scenario3_distribution_checks.csv"
    ),
    row.names = FALSE
  )
  
  
  # =====================================================
  # Plot distributions
  # =====================================================
  
  plot_file <- file.path(
    VALIDATION_DIR,
    "scenario3_distribution_validation.png"
  )
  
  png(
    filename = plot_file,
    width = 2200,
    height = 1800,
    res = 220
  )
  
  old_par <- par(
    mfrow = c(2, 2),
    mar = c(4.5, 4.5, 3.5, 1.5),
    las = 1
  )
  
  # -----------------------------------------------------
  # Panel 1: Original-scale Cost
  # -----------------------------------------------------
  
  hist(
    validation_data$cost,
    breaks = "FD",
    probability = TRUE,
    main = "Original-scale Cost",
    xlab = "Cost",
    ylab = "Density",
    border = "white"
  )
  
  curve(
    dlnorm(
      x,
      meanlog =
        log(datagen_args$cost_mean0) -
        0.5 * datagen_args$cost_logvar,
      sdlog =
        sqrt(datagen_args$cost_logvar)
    ),
    from = min(validation_data$cost),
    to = max(validation_data$cost),
    add = TRUE,
    lwd = 2
  )
  
  legend(
    "topright",
    legend = c(
      "Simulated Cost",
      "Theoretical log-normal density"
    ),
    lty = c(NA, 1),
    lwd = c(NA, 2),
    pch = c(15, NA),
    bty = "n"
  )
  
  
  # -----------------------------------------------------
  # Panel 2: Centered Effect
  # -----------------------------------------------------
  
  hist(
    validation_data$centered_effect,
    breaks = "FD",
    probability = TRUE,
    main = "Centered Effect",
    xlab = expression(
      E[ijk] - mu[Eij]
    ),
    ylab = "Density",
    border = "white"
  )
  
  curve(
    dnorm(
      x,
      mean = 0,
      sd = 1
    ),
    from = min(
      validation_data$centered_effect
    ),
    to = max(
      validation_data$centered_effect
    ),
    add = TRUE,
    lwd = 2
  )
  
  legend(
    "topright",
    legend = c(
      "Simulated Effect",
      "Theoretical normal density"
    ),
    lty = c(NA, 1),
    lwd = c(NA, 2),
    pch = c(15, NA),
    bty = "n"
  )
  
  
  # -----------------------------------------------------
  # Panel 3: Q-Q plot for Effect
  # -----------------------------------------------------
  
  qqnorm(
    validation_data$centered_effect,
    main = "Normal Q-Q Plot: Effect",
    xlab = "Theoretical normal quantiles",
    ylab = "Observed Effect quantiles",
    pch = 16,
    cex = 0.35
  )
  
  qqline(
    validation_data$centered_effect,
    lwd = 2
  )
  
  
  # -----------------------------------------------------
  # Panel 4: Q-Q plot for latent log-Cost
  # -----------------------------------------------------
  
  standardized_log_cost <-
    (
      validation_data$centered_log_cost -
        theoretical_logcost_mean
    ) /
    theoretical_logcost_sd
  
  qqnorm(
    standardized_log_cost,
    main = "Normal Q-Q Plot: Latent log-Cost",
    xlab = "Theoretical normal quantiles",
    ylab = "Observed standardized quantiles",
    pch = 16,
    cex = 0.35
  )
  
  qqline(
    standardized_log_cost,
    lwd = 2
  )
  
  par(old_par)
  dev.off()
  
  
  cat("\nValidation figure saved to:\n")
  cat(plot_file, "\n")
  
  cat("\nNumerical summaries saved to:\n")
  cat(
    file.path(
      VALIDATION_DIR,
      "scenario3_distribution_summary.csv"
    ),
    "\n"
  )
  
  cat(
    file.path(
      VALIDATION_DIR,
      "scenario3_distribution_checks.csv"
    ),
    "\n"
  )
  
  cat("\nDGP validation completed. Continuing to the main simulation.\n")
}

# -----------------------------------
# 10) Run chunk
# -----------------------------------
set.seed(SEED0 + TASK_ID)
results <- vector("list", length(my_ids))

for (k in seq_along(my_ids)) {
  i <- my_ids[k]
  seed_i <- SEED0 + i
  set.seed(seed_i)
  
  dgo <- try(do.call(datagen, datagen_args), silent = TRUE)
  if (inherits(dgo, "try-error")) {
    results[[k]] <- data.frame(
      iter = i, model = MODEL_NAMES,
      inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
      ok = FALSE
    )
    next
  }
  
  tab <- eval_five_models_once(
    dgo, lambda = LAMBDA, alpha = ALPHA,
    R_boot_tsb = R_BOOT_TSB,
    seed_tsb = SEED0 + i + 99991
  )
  
  tab$iter <- i
  tab$ok   <- with(tab, is.finite(inb) & is.finite(se) & is.finite(ci_l) & is.finite(ci_u))
  results[[k]] <- tab[, c("iter", "model", "inb", "se", "ci_l", "ci_u", "ok")]
  
  if (k %% max(1, length(my_ids) %/% 10) == 0) {
    cat(sprintf("[INFO] progress: %d/%d (iter=%d)\n", k, length(my_ids), i))
  }
}

res_df <- do.call(rbind, results)

# -----------------------------------
# 11) Save RDS for this chunk (atomic)
# -----------------------------------
out_file <- file.path(OUT_DIR, sprintf("chunk_task%03d_of%03d.rds", TASK_ID, TASK_CNT))
tmp <- paste0(out_file, ".tmp")

saveRDS(list(
  meta = list(task_id = TASK_ID, task_cnt = TASK_CNT,
              nsim_total = NSIM_TOT, seed0 = SEED0, lambda = LAMBDA,
              alpha = ALPHA, inb_true = inb_true,
              datagen_args = datagen_args),
  results = res_df
), file = tmp)

file.rename(tmp, out_file)
cat("[INFO] Saved:", out_file, "\n")
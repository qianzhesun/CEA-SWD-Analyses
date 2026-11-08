#!/usr/bin/env Rscript

# =========================================================
#  Stepped-Wedge CEA — Model Simulation (Chunk Runner)
#  Per replicate (same dataset):
#    1) MLM_EM_Yang              -> model-based SE (Hessian; Yang-style EM generalized)
#    2) GEE_ind_CR3              -> CR3 robust SE
#    3) GEE_exch_CR3             -> CR3 robust SE
#    4) TSB_noshrink_BCa
#    5) TSB_noshrink_BCa_period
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
  # numDeriv is optional; EM will still run, but SE needs Hessian
  # install.packages("numDeriv") if you want Hessian-based SE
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
get_task_cnt <- function() {
  x <- Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = NA)
  if (!is.na(x) && nzchar(x)) return(as.integer(x))
  args <- commandArgs(TRUE)
  hit <- args[grepl("^--tasks=", args)]
  if (length(hit)) return(as.integer(sub("^--tasks=", "", hit[1])))
  1L
}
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
R_BOOT_TSB <- as.integer(get_arg_num("--R_boot_tsb", 250))
OUT_DIR    <- get_arg_str("--out_dir", "/gpfs/gibbs/project/li_fan/qs78/CEA-SWD-Project/Final_version/rds_out")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("[INFO] Task %d/%d | nsim_total=%d | seed0=%d | lambda=%.1f | alpha=%.3f\n",
            TASK_ID, TASK_CNT, NSIM_TOT, SEED0, LAMBDA, ALPHA))
cat("[INFO] Output dir:", normalizePath(OUT_DIR), "\n")

# -----------------------------------
# 1) Data generator
# -----------------------------------
datagen <- function(n, m, K = 2,
                    r,
                    rho0_C, rho0_E,
                    rho0_EC,   # ρ^0_EC: effect–cost ICC for two different individuals in same cluster
                    rho2_EC,   # ρ^2_EC: within-individual effect–cost ICC
                    eff, time.eff) {
  
  stopifnot(K == 2)
  if ((length(time.eff) %% K) != 0) {
    stop("length(time.eff) must be K*(nperiods-1)")
  }
  
  cv <- 0
  
  ## ---- 1) set marginal (total) SDs ----
  sigma_E <- 1                 # TOTAL (marginal) SD for effect
  sigma_C <- sigma_E / r       # TOTAL (marginal) SD for cost
  
  sigma_E_sq <- sigma_E^2
  sigma_C_sq <- sigma_C^2
  
  ## ---- 2) decompose marginal variance using ICCs ----
  tau_e_sq   <- rho0_E * sigma_E_sq
  sigma_e_sq <- (1 - rho0_E) * sigma_E_sq
  
  tau_c_sq   <- rho0_C * sigma_C_sq
  sigma_c_sq <- (1 - rho0_C) * sigma_C_sq
  
  ## ---- 3) From ρ^0_EC, ρ^2_EC derive cross-covariances ----
  sigma_bEC <- rho0_EC * sigma_E * sigma_C
  sigma_eEC <- (rho2_EC - rho0_EC) * sigma_E * sigma_C
  
  if (abs(sigma_bEC) > sqrt(tau_c_sq * tau_e_sq) + 1e-8) {
    stop("rho0_EC too large for given rho0_C / rho0_E.")
  }
  if (abs(sigma_eEC) > sqrt(sigma_c_sq * sigma_e_sq) + 1e-8) {
    stop("rho2_EC - rho0_EC too large for given residual variances.")
  }
  
  ## ---- 4) Construct Σ_b and Σ_e ----
  Sigma_b <- matrix(c(tau_e_sq,  sigma_bEC,
                      sigma_bEC, tau_c_sq),
                    nrow = 2, byrow = TRUE)
  
  Sigma_e <- matrix(c(sigma_e_sq, sigma_eEC,
                      sigma_eEC, sigma_c_sq),
                    nrow = 2, byrow = TRUE)
  
  ## ---- 5) Data generation function: sampling from Σ_b, Σ_e ----
  datagen_cont <- function(n, m, K, cv, Sigma_b, Sigma_e, eff, time.eff) {
    
    sigmac <- Sigma_b
    sigmae <- Sigma_e
    
    nperiods <- length(time.eff) / 2 + 1
    
    if (cv > 0) {
      kappa <- 1 / cv^2
      theta <- m * cv^2
      mj <- round(rgamma(n, shape = kappa, scale = theta))
    } else {
      mj <- rep(m, n)
    }
    
    # cluster index
    cluster <- rep(1:n, mj * nperiods)
    patid   <- seq(1:n)
    temp <- as.data.frame(cbind(patid, cluster))
    
    # stepped-wedge allocation matrix
    trtSeq <- matrix(0, nperiods - 1, nperiods)
    trtSeq[upper.tri(trtSeq)] <- 1
    trtSeq <- trtSeq[rep(1:nrow(trtSeq), rep(n / (nperiods - 1), (nperiods - 1))), ]
    
    if (sum(rep(n / (nperiods - 1), (nperiods - 1))) != n) {
      stop("invalid randomization scheme")
    }
    
    # time index repeated by mj for each cluster
    for (i in 1:length(mj)) {
      if (i == 1) {
        time <- rep(0:(nperiods - 1), each = mj[1])
      } else {
        time <- c(time, rep(0:(nperiods - 1), each = mj[i]))
      }
    }
    
    temp2 <- cbind(temp, time)
    temp2 <- as.data.frame(temp2)
    temp2$arm <- 0
    
    for (i in 1:nrow(temp2)) {
      temp2$arm[i] <- trtSeq[temp2$cluster[i], (temp2$time[i] + 1)]
    }
    
    for (i in 1:(nperiods - 1)) {
      temp2[, paste0("time.", i)] <- ifelse(temp2$time == i, 1, 0)
    }
    
    DATA <- temp2[rep(1:nrow(temp2), each = K), ]
    
    mu <- rep(0, K)
    epsilon <- MASS::mvrnorm(n * nperiods * m, mu = mu, Sigma = sigmae)
    
    g <- MASS::mvrnorm(n, mu = mu, Sigma = sigmac)
    gamma <- g[rep(1:nrow(g), mj * nperiods), ]
    
    time.effect <- rep(0, K)
    for (i in 1:(nperiods - 1)) {
      time.effect <- time.effect +
        matrix(temp2[, paste0("time.", i)]) %*%
        matrix(time.eff[c(i, (i + nperiods - 1))], nrow = 1)
    }
    
    Y <- time.effect + matrix(temp2$arm) %*% matrix(eff, nrow = 1) +
      gamma + epsilon
    colnames(Y) <- paste("out", seq(1, K), sep = "")
    
    Yc    <- as.vector(t(Y))
    label <- rep(1:K, times = nrow(Y))   # 1,2,1,2,...
    
    full  <- data.frame(cbind(DATA, Yc, label))
    short <- cbind(temp2, Y)
    
    list(long = full, short = short, nperiods = nperiods)
  }
  
  datagen_cont(n, m, K, cv, Sigma_b, Sigma_e, eff, time.eff)
}

# -----------------------------------
# 2) Design builder (LONG) for bivariate models (GEE)
# -----------------------------------
build_long_design <- function(df_long) {
  df_long$label  <- factor(df_long$label, levels = c(1, 2), labels = c("effect", "cost"))
  df_long$yL     <- df_long$Yc
  df_long$arm    <- as.numeric(df_long$arm)
  df_long$time_f <- factor(df_long$time)  # period fixed effects
  
  # FE: allow different period effects per outcome + different treat effect for effect vs cost
  fe <- yL ~ label * time_f + arm * label
  
  # two outcome-specific cluster random intercept dummies (kept for compatibility; not used now)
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
    # Higham (1988) nearest PD projection via Matrix::nearPD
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



# -----------------------------------
# 4B) GEE (CR3 robust)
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
  
  #inb_em_kendra <- fit_em_kendra_once(dat$short, lambda = lambda, alpha = alpha)
  
  # 1) EM-MLM (Yang generalized)
  inb_em_yang <- fit_em_yang_once(dat$short, lambda = lambda, alpha = alpha)
  
  # 2) GEE_ind (CR3)
  g_ind  <- fit_gee_ind_cr3(bd$df, bd$form_fe)
  inb_gi <- to_inb(g_ind, lambda, alpha)
  
  # 3) GEE_exch (CR3)
  g_exc  <- fit_gee_exch_cr3(bd$df, bd$form_fe)
  inb_ge <- to_inb(g_exc, lambda, alpha)
  
  # 4) TSB no-shrink (BCa) — original (Stage2 pools across periods)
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
    data.frame(model = "MLM_EM_Yang",              t(inb_em_yang)),
    data.frame(model = "GEE_ind_CR3",              t(inb_gi)),
    data.frame(model = "GEE_exch_CR3",             t(inb_ge)),
    data.frame(model = "TSB_no_shrink_BCa",        t(inb_tsb_ns)),
    data.frame(model = "TSB_no_shrink_BCa_period", t(inb_tsb_ns_p))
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
  "MLM_EM_Yang",
  "GEE_ind_CR3",
  "GEE_exch_CR3",
  "TSB_no_shrink_BCa",
  "TSB_no_shrink_BCa_period"
)

# -----------------------------------
# 9) Scenario
# -----------------------------------
datagen_args <- list(
  n = 16,          # I=16 clusters
  m = 50,          # K=50 individuals/cluster-period
  r = 0.1,         # sigma_C=1/r=10, lambda*r=100
  rho0_E = 0.05,   # within-period effect ICC
  rho0_C = 0.05,   # rho0_C=rho0_E=0.05
  rho0_EC = 0.025, # rho0_EC=0.5*rho0_E=0.025
  rho2_EC = 0.5,   # within-individual effect-cost correlation
  eff = c(0.5, 5), # alpha1=0.5*sigma_E=0.5; gamma1=0.5*sigma_C=5; true INMB=1000*0.5-5=495
  time.eff = c(
    0.0625, 0.1250, 0.1875, 0.2500, # alpha0j=0.25*1*(j-1)/4, j=2,...,5
    0.6250, 1.2500, 1.8750, 2.5000  # gamma0j=0.25*10*(j-1)/4, j=2,...,5
  )                                 # length=8, so J=8/2+1=5; no Sigma_s, hence CAC=1
)

inb_true <- LAMBDA * datagen_args$eff[1] - datagen_args$eff[2] # 1000*0.5-5=495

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

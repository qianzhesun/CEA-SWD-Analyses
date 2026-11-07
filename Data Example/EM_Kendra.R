#!/usr/bin/env Rscript

# =========================================================
# REAL DATA — Stepped-Wedge CEA (Bivariate)
# Problems in uncorrected version
# 1) In step E (the expectation step), where the "global maximum period number (t)" is forcibly used to repeatedly traverse all groups.
# "Array out-of-bounds error" during the extraction of cross covariance in step E
# For group j, the size of its posterior covariance matrix Nujj is dynamic and is determined by the actual #periods. It contains 1 b_j module and nperiods[j] s_{jt} modules.


#  Kendra-style EM for INCOMPLETE DESIGN
#
#  Main features:
#    1) Real-data input with paired outcomes:
#         - out1 = effect
#         - out2 = cost
#    2) Pair-level complete-case removal:
#         - drop rows where either outcome is missing
#    3) Structural missingness is allowed:
#         - some cluster-period cells may be empty
#         - NO imputation for empty cells
#    4) Nested-exchangeable random effects:
#         - cluster random intercept:      b_j
#         - cluster-period random effect:  s_jt
#         - residual:                      e_ijt
#    5) Incomplete-design EM:
#         - each cluster uses only its observed periods
#         - no balanced-design requirement
#    6) INB:
#         INB = lambda * dE - dC
#       with Hessian-based SE/CI if available
#
#  Notes:
#    - This is an observed-data implementation for incomplete stepped-wedge designs.
#    - Empty cluster-period cells remain empty.
#    - The log-likelihood is written in general block-matrix form.
# =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(lme4)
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

# Optional cost scaling for numerical stability.
# If COST_SCALE = 1000, model is fit on out2_scaled = out2 / 1000,
# but all reported treatment effects / INB / SE are converted back
# to ORIGINAL cost units.
COST_SCALE <- 1000


# =========================================================
# 1) Read and map variables
# =========================================================
cat("[INFO] Reading:", f, "\n")
dt <- fread(f)

stopifnot(all(c("id_cluster", "site", "time", "trt") %in% names(dt)))
stopifnot(all(c("out_cont_2", "out_cont_3") %in% names(dt)))

dt <- dt %>%
  mutate(
    cluster = factor(as.integer(id_cluster)),
    site    = factor(as.integer(site)),
    time    = factor(as.integer(time)),

    # IMPORTANT:
    # Use explicit numeric conversion for treatment if original coding is 0/1.
    # If trt is already numeric-like, this keeps the intended coding.
    arm     = as.numeric(as.character(trt)),

    # outcome mapping
    out1    = as.numeric(out_cont_2),   # effect
    out2    = as.numeric(out_cont_3)    # cost (original units)
  )

cat("\n=== BASIC CHECKS ===\n")
cat("Total rows:", nrow(dt), "\n")
cat("Clusters:  ", length(unique(dt$cluster)), "\n")
cat("Sites:     ", length(unique(dt$site)), "\n")
cat("Periods:   ", length(unique(dt$time)), "\n")
cat("Arm levels:", paste(sort(unique(dt$arm)), collapse = ", "), "\n")

# Quick treatment coding check
cat("\n=== TREATMENT CODING CHECK ===\n")
print(table(raw_trt = dt$trt, arm = dt$arm, useNA = "ifany"))


# =========================================================
# 2) Pair-level missingness handling
# =========================================================
dt <- dt %>%
  mutate(
    miss_pair = (!is.finite(out1)) | (!is.finite(out2))
  )

cat("\n=== PAIR-LEVEL MISSINGNESS ===\n")
cat("Rows with missing effect/cost pair:", sum(dt$miss_pair), "\n")

if (DROP_INCOMPLETE_PAIRS) {
  dt <- dt %>% filter(!miss_pair)
  cat("[INFO] After dropping incomplete pairs:", nrow(dt), "rows remain.\n")
} else {
  stop("[ERROR] This implementation assumes pair-level complete-case deletion.")
}

# Cost scaling for numerical stability
dt <- dt %>%
  mutate(out2_scaled = out2 / COST_SCALE)


# =========================================================
# 3) Inspect incomplete design structure
# =========================================================
cat("\n=== STRUCTURAL MISSINGNESS / INCOMPLETE DESIGN ===\n")
cp_tab <- table(dt$cluster, dt$time)
n_empty <- sum(cp_tab == 0)
cat("Number of empty cluster-period cells:", n_empty, "\n")
cat("Observed cluster-period cells:", sum(cp_tab > 0), "\n")

# Build observed cluster-period ID only for cells that actually exist.
# Empty cells are simply absent from the data.
dt <- dt %>%
  mutate(cluster_period = interaction(cluster, time, drop = TRUE))


# =========================================================
# 4) Utility helpers
# =========================================================
make_pd <- function(S, tol = 1e-8,
                    keepDiag = TRUE,
                    corr = FALSE,
                    conv.tol = 1e-7) {
  as.matrix(Matrix::nearPD(
    S,
    corr = corr,
    keepDiag = keepDiag,
    ensureSymmetry = TRUE,
    posd.tol = tol,
    conv.tol = conv.tol
  )$mat)
}

safe_chol_inv <- function(S, tol_pd = 1e-8) {
  S_pd <- make_pd(S, tol = tol_pd, keepDiag = TRUE, corr = FALSE)
  chol2inv(chol(S_pd))
}

safe_logdet <- function(S, tol_pd = 1e-8) {
  S_pd <- make_pd(S, tol = tol_pd, keepDiag = TRUE, corr = FALSE)
  R <- chol(S_pd)
  2 * sum(log(diag(R)))
}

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


# =========================================================
# 5) Incomplete-design Kendra EM
#    General observed-data EM:
#      Y_ijt = X_ijt beta + b_j + s_jt + e_ijt
# =========================================================
EM.estim_kendra_incomplete <- function(data,
                                       formula1, formula2,
                                       cluster_var = "cluster",
                                       cluster_period_var = "cluster_period",
                                       maxiter = 500,
                                       epsilon = 1e-4,
                                       verbose = FALSE,
                                       tol_pd = 1e-8,
                                       floorv = 1e-6) {

  # -------------------------------------------------------
  # Convert to plain data.frame to avoid data.table semantics
  # -------------------------------------------------------
  data <- as.data.frame(data)

  # -------------------------------------------------------
  # 5.1 Initialization via lmer
  # -------------------------------------------------------
  fm1 <- tryCatch(
    lmer(update(formula1, . ~ . + (1 | .cluster_tmp) + (1 | .cp_tmp)),
         data = transform(data,
                          .cluster_tmp = data[[cluster_var]],
                          .cp_tmp      = data[[cluster_period_var]]),
         REML = FALSE),
    error = function(e) e
  )

  fm2 <- tryCatch(
    lmer(update(formula2, . ~ . + (1 | .cluster_tmp) + (1 | .cp_tmp)),
         data = transform(data,
                          .cluster_tmp = data[[cluster_var]],
                          .cp_tmp      = data[[cluster_period_var]]),
         REML = FALSE),
    error = function(e) e
  )

  if (inherits(fm1, "error") || inherits(fm2, "error")) {
    cat("\n[INIT ERROR] lmer failed.\n")
    if (inherits(fm1, "error")) cat("fm1:", conditionMessage(fm1), "\n")
    if (inherits(fm2, "error")) cat("fm2:", conditionMessage(fm2), "\n")
    return(list(
      ok = FALSE,
      theta = NULL,
      loglik = NA_real_,
      iter = 0,
      Vtheta = matrix(NA_real_, 1, 1),
      X_names = character(0),
      SEcheck = "INIT_LMER_FAIL"
    ))
  }

  # -------------------------------------------------------
  # 5.2 Build common fixed-effect design matrix
  # -------------------------------------------------------
  X <- model.matrix(formula1, data = data)
  X_names <- colnames(X)
  p <- ncol(X)

  zeta <- c(as.numeric(fixef(fm1)), as.numeric(fixef(fm2)))
  if (length(zeta) != 2 * p) {
    return(list(
      ok = FALSE,
      theta = NULL,
      loglik = NA_real_,
      iter = 0,
      Vtheta = matrix(NA_real_, 1, 1),
      X_names = X_names,
      SEcheck = "INIT_ZETA_LEN_MISMATCH"
    ))
  }

  beta1 <- zeta[1:p]
  beta2 <- zeta[(p + 1):(2 * p)]

  # -------------------------------------------------------
  # 5.3 Outcomes
  # -------------------------------------------------------
  out1_name <- all.vars(formula1)[1]
  out2_name <- all.vars(formula2)[1]
  Y <- as.matrix(data[, c(out1_name, out2_name), drop = FALSE])

  stopifnot(nrow(X) == nrow(Y), nrow(Y) == nrow(data))

  # -------------------------------------------------------
  # 5.4 ID construction
  #     - ID : cluster index per row
  #     - IDp: observed cluster-period index per row
  # -------------------------------------------------------
  ID  <- as.integer(factor(data[[cluster_var]]))
  IDp <- as.integer(factor(data[[cluster_period_var]]))

  n  <- length(unique(ID))    # number of clusters
  np <- length(unique(IDp))   # number of observed cluster-period blocks

  # row indices by cluster
  rows_by_cluster <- split(seq_len(nrow(data)), ID)

  # for each cluster, record its observed cluster-period levels
  cp_levels_by_cluster <- vector("list", n)
  per_local_by_cluster <- vector("list", n)

  for (j in seq_len(n)) {
    idx_j <- rows_by_cluster[[j]]
    cp_ids_j <- IDp[idx_j]
    cp_levels <- unique(cp_ids_j)
    cp_levels_by_cluster[[j]] <- cp_levels

    # local position of each row's cluster-period among cluster j's observed periods
    per_local_by_cluster[[j]] <- match(cp_ids_j, cp_levels)
  }

  # counts
  m_cluster <- as.integer(table(ID))   # rows per cluster
  m_cp      <- as.integer(table(IDp))  # rows per observed cluster-period block

  # -------------------------------------------------------
  # 5.5 Initialize covariance components from lmer
  # -------------------------------------------------------
  get_vcov_lmer <- function(fm, grp_name) {
    vc <- as.data.frame(VarCorr(fm))
    hit <- vc[vc$grp == grp_name, "vcov"]
    if (length(hit) == 0) return(NA_real_)
    as.numeric(hit[1])
  }

  s2phi1 <- get_vcov_lmer(fm1, ".cluster_tmp")
  s2phi2 <- get_vcov_lmer(fm2, ".cluster_tmp")
  s2psi1 <- get_vcov_lmer(fm1, ".cp_tmp")
  s2psi2 <- get_vcov_lmer(fm2, ".cp_tmp")
  s2e1   <- get_vcov_lmer(fm1, "Residual")
  s2e2   <- get_vcov_lmer(fm2, "Residual")

  s2phi1 <- ifelse(!is.finite(s2phi1) || s2phi1 <= 0, floorv, s2phi1)
  s2phi2 <- ifelse(!is.finite(s2phi2) || s2phi2 <= 0, floorv, s2phi2)
  s2psi1 <- ifelse(!is.finite(s2psi1) || s2psi1 <= 0, floorv, s2psi1)
  s2psi2 <- ifelse(!is.finite(s2psi2) || s2psi2 <= 0, floorv, s2psi2)
  s2e1   <- ifelse(!is.finite(s2e1)   || s2e1   <= 0, floorv, s2e1)
  s2e2   <- ifelse(!is.finite(s2e2)   || s2e2   <= 0, floorv, s2e2)

  SigmaPhi <- make_pd(diag(c(s2phi1, s2phi2)))
  SigmaPsi <- make_pd(diag(c(s2psi1, s2psi2)))
  SigmaE   <- make_pd(diag(c(s2e1, s2e2)))

  InvS2Phi <- safe_chol_inv(SigmaPhi, tol_pd = tol_pd)
  InvS2Psi <- safe_chol_inv(SigmaPsi, tol_pd = tol_pd)
  InvS2E   <- safe_chol_inv(SigmaE,   tol_pd = tol_pd)

  # -------------------------------------------------------
  # 5.6 Helper to build cluster-specific Z_j and G_j
  #     Each cluster j uses only its OBSERVED periods
  # -------------------------------------------------------
  build_cluster_mats <- function(j, SigmaPhi_loc, SigmaPsi_loc, SigmaE_loc) {
    idx_j <- rows_by_cluster[[j]]
    mj    <- length(idx_j)
    t_j   <- length(cp_levels_by_cluster[[j]]) # During the initialization phase, the set of actual periods existing in the current group was extracted and its length was calculated.
    per_local <- per_local_by_cluster[[j]]

    # q_j = dimension of random effects for cluster j:
    #   b_j (2-dim) + one 2-dim s_jt per observed period
    q_j <- 2 * (1 + t_j)

    # Z_j: (2*mj) x q_j
    Zj <- Matrix(0, nrow = 2 * mj, ncol = q_j, sparse = TRUE)

    for (r in seq_len(mj)) {
      row_block <- ((r - 1) * 2 + 1):((r - 1) * 2 + 2)

      # cluster random effect block
      Zj[row_block, 1:2] <- Diagonal(2)

      # cluster-period random effect block for row r
      p_loc <- per_local[r]
      col_block <- (2 + (p_loc - 1) * 2 + 1):(2 + p_loc * 2)
      Zj[row_block, col_block] <- Diagonal(2)
    }

    # G_j = blockdiag(SigmaPhi, SigmaPsi, ..., SigmaPsi), one SigmaPsi per observed period
    # When a group is absent for a certain period, the corresponding prior variance matrix needs to be supplemented with one more piece.
    Gj <- as.matrix(bdiag_dense(c(list(SigmaPhi_loc), rep(list(SigmaPsi_loc), t_j))))

    # R_j = I_mj \kron SigmaE
    Rj <- as.matrix(kronecker(diag(mj), SigmaE_loc))

    list(
      idx_j = idx_j,
      mj = mj,
      t_j = t_j,
      Zj = Zj,
      Gj = Gj,
      Rj = Rj
    )
  }

  # -------------------------------------------------------
  # 5.7 General observed-data log-likelihood
  #     For each cluster:
  #       Vobs_j = Z_j G_j Z_j' + R_j
  # -------------------------------------------------------
  loglik <- function(theta) {
    beta1_loc <- theta[1:p]
    beta2_loc <- theta[(p + 1):(2 * p)]
    idx <- 2 * p

    SigmaPhi_loc <- matrix(theta[(idx + 1):(idx + 4)], 2, 2, byrow = TRUE)
    SigmaPsi_loc <- matrix(theta[(idx + 5):(idx + 8)], 2, 2, byrow = TRUE)
    SigmaE_loc   <- matrix(theta[(idx + 9):(idx + 12)], 2, 2, byrow = TRUE)

    SigmaPhi_loc <- make_pd(SigmaPhi_loc, tol = tol_pd)
    SigmaPsi_loc <- make_pd(SigmaPsi_loc, tol = tol_pd)
    SigmaE_loc   <- make_pd(SigmaE_loc,   tol = tol_pd)

    ll <- 0

    for (j in seq_len(n)) {
      mats <- build_cluster_mats(j, SigmaPhi_loc, SigmaPsi_loc, SigmaE_loc)

      idx_j <- mats$idx_j
      Yj <- Y[idx_j, , drop = FALSE]
      Xj <- X[idx_j, , drop = FALSE]

      residj <- Yj - cbind(Xj %*% beta1_loc, Xj %*% beta2_loc)
      yvec <- as.numeric(t(residj))

      Vobs_j <- as.matrix(mats$Zj %*% mats$Gj %*% t(mats$Zj) + mats$Rj)
      Vobs_j <- make_pd(Vobs_j, tol = tol_pd)

      ll <- ll - 0.5 * (
        safe_logdet(Vobs_j, tol_pd = tol_pd) +
          as.numeric(t(yvec) %*% safe_chol_inv(Vobs_j, tol_pd = tol_pd) %*% yvec)
      )
    }

    ll
  }

  # -------------------------------------------------------
  # 5.8 Initial log-likelihood (zeta, Phi, Psi, E)
  # -------------------------------------------------------
  theta <- c(
    zeta,
    c(t(SigmaPhi)),
    c(t(SigmaPsi)),
    c(t(SigmaE))
  )

  LLold <- tryCatch(loglik(theta), error = function(e) NA_real_)
  if (!is.finite(LLold)) {
    return(list(
      ok = FALSE,
      theta = list(zeta = zeta, SigmaPhi = SigmaPhi, SigmaPsi = SigmaPsi, SigmaE = SigmaE),
      loglik = NA_real_,
      iter = 0,
      Vtheta = matrix(NA_real_, length(theta), length(theta)),
      X_names = X_names,
      SEcheck = "LL_INIT_FAIL"
    ))
  }

  # -------------------------------------------------------
  # 5.9 EM storage
  # -------------------------------------------------------
  delta <- 2 * epsilon
  iter  <- 1
  ok_em <- TRUE

  while (iter <= maxiter && delta > epsilon) {

    # E-step storage
    ESSphi1    <- matrix(0, n, 2)
    ESSphi2    <- array(0, dim = c(2, 2, n))

    ESSpsi1    <- matrix(0, np, 2)
    ESSpsi2    <- array(0, dim = c(2, 2, np))

    # cross terms between cluster and cluster-period RE
    ESSphipsi2 <- array(0, dim = c(2, 2, np))

    # ---------------------------------------------------
    # E-step
    # For cluster j:
    #   u_j = (b_j, s_jt1, ..., s_jt_{t_j})
    # ---------------------------------------------------
    for (j in seq_len(n)) {
      mats <- build_cluster_mats(j, SigmaPhi, SigmaPsi, SigmaE)

      idx_j <- mats$idx_j
      Yj <- Y[idx_j, , drop = FALSE]
      Xj <- X[idx_j, , drop = FALSE]

      residj <- Yj - cbind(Xj %*% beta1, Xj %*% beta2)
      yvec <- as.numeric(t(residj))

      Zj <- mats$Zj
      Gj <- mats$Gj
      Rj <- mats$Rj
      t_j <- mats$t_j

      InvGj <- safe_chol_inv(Gj, tol_pd = tol_pd)
      InvRj <- safe_chol_inv(Rj, tol_pd = tol_pd)

      # posterior covariance of random effects for cluster j
      Vj <- tryCatch(
        solve(InvGj + as.matrix(t(Zj) %*% InvRj %*% Zj)),
        error = function(e) NULL
      )
      if (is.null(Vj) || any(!is.finite(Vj))) {
        ok_em <- FALSE
        break
      }
      Vj <- make_pd(Vj, tol = tol_pd)

      # posterior mean
      Muj <- as.numeric(Vj %*% as.matrix(t(Zj) %*% InvRj %*% yvec))

      # posterior second moment
      Nuj <- Vj + tcrossprod(Muj)

      # first 2 entries = cluster random effect b_j
      ESSphi1[j, ]  <- Muj[1:2]
      ESSphi2[, , j] <- Nuj[1:2, 1:2, drop = FALSE]

      # cluster-period random effects
      cp_levels <- cp_levels_by_cluster[[j]]

      # Dynamically calculate the exact row/column index (a to b) of the p_loc period in the matrix.
      for (p_loc in seq_len(t_j)) {
        global_p <- cp_levels[p_loc]

        a <- 2 + (p_loc - 1) * 2 + 1
        b <- 2 + p_loc * 2

        # Use the calculated index to precisely slice the matrix.
        ESSpsi1[global_p, ] <- ESSpsi1[global_p, ] + as.numeric(Muj[a:b])

        ESSpsi2[, , global_p] <- ESSpsi2[, , global_p] +
          Nuj[a:b, a:b, drop = FALSE]

        ESSphipsi2[, , global_p] <- ESSphipsi2[, , global_p] +
          (Nuj[1:2, a:b, drop = FALSE] + Nuj[a:b, 1:2, drop = FALSE])
      }
    }

    if (!ok_em) break

    # ---------------------------------------------------
    # M-step: SigmaPhi, SigmaPsi
    # ---------------------------------------------------
    SigmaPhi <- apply(ESSphi2, 1:2, sum) / n
    SigmaPhi <- make_pd((SigmaPhi + t(SigmaPhi)) / 2, tol = tol_pd)
    InvS2Phi <- safe_chol_inv(SigmaPhi, tol_pd = tol_pd)

    SigmaPsi <- apply(ESSpsi2, 1:2, sum) / np
    SigmaPsi <- make_pd((SigmaPsi + t(SigmaPsi)) / 2, tol = tol_pd)
    InvS2Psi <- safe_chol_inv(SigmaPsi, tol_pd = tol_pd)

    # ---------------------------------------------------
    # M-step: fixed effects zeta
    #   Y - E[b_j | Y] - E[s_jt | Y]
    # ---------------------------------------------------
    XXt <- crossprod(X)
    Vzeta <- tryCatch(
      solve(kronecker(InvS2E, XXt)),
      error = function(e) NULL
    )
    if (is.null(Vzeta) || any(!is.finite(Vzeta))) {
      ok_em <- FALSE
      break
    }

    rz1 <- crossprod(X, Y[, 1] - ESSphi1[ID, 1] - ESSpsi1[IDp, 1])
    rz2 <- crossprod(X, Y[, 2] - ESSphi1[ID, 2] - ESSpsi1[IDp, 2])

    zeta <- as.numeric(
      Vzeta %*% rbind(
        InvS2E[1, 1] * rz1 + InvS2E[1, 2] * rz2,
        InvS2E[2, 1] * rz1 + InvS2E[2, 2] * rz2
      )
    )

    beta1 <- zeta[1:p]
    beta2 <- zeta[(p + 1):(2 * p)]

    # ---------------------------------------------------
    # M-step: SigmaE
    # residual after removing posterior means
    # ---------------------------------------------------
    re <- Y - cbind(X %*% beta1, X %*% beta2)

    rss <- crossprod(re) +
      rowSums(sweep(ESSphi2, 3, m_cluster, FUN = "*"), dims = 2) +
      rowSums(sweep(ESSpsi2, 3, m_cp,      FUN = "*"), dims = 2) -
      crossprod(ESSphi1, rowsum(re, ID)) - crossprod(rowsum(re, ID), ESSphi1) -
      crossprod(ESSpsi1, rowsum(re, IDp)) - crossprod(rowsum(re, IDp), ESSpsi1) +
      rowSums(sweep(ESSphipsi2, 3, m_cp, FUN = "*"), dims = 2)

    SigmaE <- rss / nrow(Y)
    SigmaE <- make_pd((SigmaE + t(SigmaE)) / 2, tol = tol_pd)
    InvS2E <- safe_chol_inv(SigmaE, tol_pd = tol_pd)

    # ---------------------------------------------------
    # convergence
    # ---------------------------------------------------
    theta <- c(
      zeta,
      c(t(SigmaPhi)),
      c(t(SigmaPsi)),
      c(t(SigmaE))
    )

    LLnew <- tryCatch(loglik(theta), error = function(e) NA_real_)
    if (!is.finite(LLnew)) {
      ok_em <- FALSE
      break
    }

    delta <- abs(LLnew - LLold)
    LLold <- LLnew

    if (verbose) {
      cat("iter =", iter, "logLik =", LLnew, "delta =", delta, "\n")
    }

    iter <- iter + 1
  }

  # -------------------------------------------------------
  # 5.10 Hessian-based covariance for theta
  # -------------------------------------------------------
  thetah_final <- c(
    zeta,
    c(t(SigmaPhi)),
    c(t(SigmaPsi)),
    c(t(SigmaE))
  )

  Vtheta <- matrix(NA_real_, length(thetah_final), length(thetah_final))
  SEcheck <- if (ok_em) "SKIPPED" else "EM_FAIL"

  if (ok_em) {
    H <- try(numDeriv::hessian(loglik, thetah_final), silent = TRUE)
    if (!inherits(H, "try-error") && all(is.finite(H))) {
      G <- try(solve(-H), silent = TRUE)
      if (!inherits(G, "try-error") && all(is.finite(G))) {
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
    ok = isTRUE(ok_em),
    theta = list(
      zeta = zeta,
      SigmaPhi = SigmaPhi,
      SigmaPsi = SigmaPsi,
      SigmaE = SigmaE
    ),
    loglik = LLold,
    iter = iter,
    Vtheta = Vtheta,
    X_names = X_names,
    SEcheck = SEcheck
  )
}


# =========================================================
# 6) Wrapper for real-data Kendra EM
# =========================================================
fit_em_kendra_real <- function(dat,
                               lambda = 1000,
                               alpha = 0.05,
                               maxiter = 500,
                               epsilon = 1e-4,
                               cost_scale = 1000) {

  dat2 <- dat

  # Keep factor structure stable
  dat2$cluster <- factor(dat2$cluster)
  dat2$time    <- factor(dat2$time)
  dat2$site    <- factor(dat2$site)

  # Rebuild observed cluster-period id from actual observed rows only
  dat2$cluster_period <- interaction(dat2$cluster, dat2$time, drop = TRUE)

  # Fixed effects:
  # same FE structure for both outcomes
  form1 <- out1        ~ arm + time + site
  form2 <- out2_scaled ~ arm + time + site

  em <- tryCatch(
    EM.estim_kendra_incomplete(
      data = dat2,
      formula1 = form1,
      formula2 = form2,
      cluster_var = "cluster",
      cluster_period_var = "cluster_period",
      maxiter = maxiter,
      epsilon = epsilon,
      verbose = FALSE
    ),
    error = function(e) {
      cat("\n[EM ERROR]", conditionMessage(e), "\n")
      NULL
    }
  )

  if (is.null(em) || !isTRUE(em$ok) || is.null(em$theta$zeta) || any(!is.finite(em$theta$zeta))) {
    return(list(
      ok = FALSE,
      msg = "Kendra EM failed",
      dE = NA_real_,
      dC = NA_real_,
      inb = NA_real_,
      se = NA_real_,
      ci_l = NA_real_,
      ci_u = NA_real_,
      em = em
    ))
  }

  X_names <- em$X_names
  p <- length(X_names)

  arm_idx <- which(X_names == "arm")
  if (length(arm_idx) != 1L) {
    return(list(
      ok = FALSE,
      msg = "arm coefficient not found uniquely",
      dE = NA_real_,
      dC = NA_real_,
      inb = NA_real_,
      se = NA_real_,
      ci_l = NA_real_,
      ci_u = NA_real_,
      em = em
    ))
  }

  zeta <- as.numeric(em$theta$zeta)
  beta1 <- zeta[1:p]
  beta2 <- zeta[(p + 1):(2 * p)]

  # effect treatment effect
  dE <- as.numeric(beta1[arm_idx])

  # cost treatment effect is estimated on scaled cost units
  dC_scaled <- as.numeric(beta2[arm_idx])
  dC <- dC_scaled * cost_scale

  inb <- lambda * dE - dC

  # Hessian-based SE if available
  Vtheta <- em$Vtheta
  if (is.null(Vtheta) || any(!is.finite(Vtheta)) || any(dim(Vtheta) < 2 * p)) {
    return(list(
      ok = TRUE,
      msg = "Point estimate available; Hessian-based SE unavailable",
      dE = dE,
      dC = dC,
      inb = inb,
      se = NA_real_,
      ci_l = NA_real_,
      ci_u = NA_real_,
      em = em
    ))
  }

  idx1 <- 1:p
  idx2 <- (p + 1):(2 * p)

  V11 <- Vtheta[idx1, idx1, drop = FALSE]
  V22 <- Vtheta[idx2, idx2, drop = FALSE]
  V12 <- Vtheta[idx1, idx2, drop = FALSE]

  vE_scaled <- as.numeric(V11[arm_idx, arm_idx])
  vC_scaled <- as.numeric(V22[arm_idx, arm_idx])
  cEC_scaled <- as.numeric(V12[arm_idx, arm_idx])

  # Convert variance/covariance back to ORIGINAL cost units
  vE <- vE_scaled
  vC <- vC_scaled * cost_scale^2
  cEC <- cEC_scaled * cost_scale

  var_inb <- lambda^2 * vE + vC - 2 * lambda * cEC
  se <- sqrt(pmax(var_inb, 0))
  z <- qnorm(1 - alpha / 2)

  list(
    ok = TRUE,
    msg = "OK",
    dE = dE,
    dC = dC,
    inb = inb,
    se = se,
    ci_l = inb - z * se,
    ci_u = inb + z * se,
    em = em
  )
}


# =========================================================
# 7) ICC / rho extraction for nested-exchangeable model
#    based on SigmaPhi (cluster), SigmaPsi (cluster-period),
#    SigmaE (residual)
# =========================================================
calc_rho_nested_exchangeable <- function(SigmaPhi, SigmaPsi, SigmaE, cost_scale = 1) {
  stopifnot(
    is.matrix(SigmaPhi), all(dim(SigmaPhi) == c(2, 2)),
    is.matrix(SigmaPsi), all(dim(SigmaPsi) == c(2, 2)),
    is.matrix(SigmaE),   all(dim(SigmaE)   == c(2, 2))
  )

  unscale_cov2 <- function(S, s) {
    S2 <- S
    S2[2, 2] <- S2[2, 2] * s^2
    S2[1, 2] <- S2[1, 2] * s
    S2[2, 1] <- S2[2, 1] * s
    S2
  }

  SigmaPhi_u <- unscale_cov2(SigmaPhi, cost_scale)
  SigmaPsi_u <- unscale_cov2(SigmaPsi, cost_scale)
  SigmaE_u   <- unscale_cov2(SigmaE,   cost_scale)

  SigmaTot <- SigmaPhi_u + SigmaPsi_u + SigmaE_u

  rho0_E <- as.numeric((SigmaPhi_u[1,1] + SigmaPsi_u[1,1]) / SigmaTot[1,1])
  rho1_E <- as.numeric(SigmaPhi_u[1,1] / SigmaTot[1,1])

  rho0_C <- as.numeric((SigmaPhi_u[2,2] + SigmaPsi_u[2,2]) / SigmaTot[2,2])
  rho1_C <- as.numeric(SigmaPhi_u[2,2] / SigmaTot[2,2])

  rho0_EC <- as.numeric((SigmaPhi_u[1,2] + SigmaPsi_u[1,2]) /
                          sqrt(SigmaTot[1,1] * SigmaTot[2,2]))

  rho1_EC <- as.numeric(SigmaPhi_u[1,2] /
                          sqrt(SigmaTot[1,1] * SigmaTot[2,2]))

  rho2_EC <- as.numeric((SigmaPhi_u[1,2] + SigmaPsi_u[1,2] + SigmaE_u[1,2]) /
                          sqrt(SigmaTot[1,1] * SigmaTot[2,2]))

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
# 8) Run
# =========================================================
set.seed(SEED0)

cat("\n=== FIT: Kendra EM (real data, incomplete design) ===\n")
res <- fit_em_kendra_real(
  dt,
  lambda = LAMBDA,
  alpha = ALPHA,
  maxiter = MAXITER,
  epsilon = EPSILON,
  cost_scale = COST_SCALE
)

if (!is.null(res$em)) {
  cat("\n--- EM diagnostics ---\n")
  cat("ok:     ", isTRUE(res$em$ok), "\n")
  cat("iter:   ", res$em$iter, "\n")
  cat("loglik: ", res$em$loglik, "\n")
  cat("SEcheck:", res$em$SEcheck, "\n")
}

cat("\n--- Treatment effects (arm coefficient) ---\n")
cat("dE (effect):", res$dE, "\n")
cat("dC (cost, ORIGINAL units):", res$dC, "\n")

cat("\n--- INB (lambda * dE - dC) ---\n")
print(c(inb = res$inb, se = res$se, ci_l = res$ci_l, ci_u = res$ci_u))

if (!is.null(res$em) && isTRUE(res$em$ok)) {
  SigmaPhi_hat <- res$em$theta$SigmaPhi
  SigmaPsi_hat <- res$em$theta$SigmaPsi
  SigmaE_hat   <- res$em$theta$SigmaE

  rho_hat <- calc_rho_nested_exchangeable(
    SigmaPhi_hat, SigmaPsi_hat, SigmaE_hat,
    cost_scale = COST_SCALE
  )

  cat("\n--- ICC / rho (Nested exchangeable style) ---\n")
  print(rho_hat)
} else {
  cat("\n--- ICC / rho ---\n")
  cat("Not available (EM failed).\n")
}

cat("\nDONE.\n")


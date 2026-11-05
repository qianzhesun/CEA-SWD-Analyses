#!/usr/bin/env Rscript

# =========================================================
#  REAL DATA — Stepped-Wedge CEA (Bivariate) : EM-Kendra ONLY
#
#  What this script does:
#    1) Read real SW-CRT data (effect=out_cont_1, cost=out_cont_3)
#    2) Drop incomplete outcome pairs (if either out1/out2 missing)
#    3) Fit Kendra-style EM bivariate mixed model:
#         - random intercept at CLUSTER level:        (1 | cluster)
#         - random intercept at CLUSTER-PERIOD level: (1 | cluster.period)
#         - fixed effects (same RHS for both outcomes): arm + time + site
#    4) Report:
#         - dLOS (arm coefficient for LOS), dE = -dLOS, and dC
#         - INB = lambda * dE - dC
#
# Important:
#   - This version preserves the overall Kendra-EM structure as much as possible,
#     while adapting the internal EM/log-likelihood logic to allow:
#         * incomplete / non-rectangular cluster-period structure
#         * unequal cluster-period sizes
#   - Fixed effects, outcome extraction, cost scaling, and INB reporting
#     remain consistent with the original real-data wrapper.
#
#  Cost scaling:
#    - Model uses out2_scaled = out2 / COST_SCALE
#    - INB and dC are reported back in ORIGINAL cost units
# =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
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
stopifnot(all(c("out_cont_1", "out_cont_3") %in% names(dt)))

dt <- dt %>%
  mutate(
    cluster = factor(as.integer(id_cluster)),
    site    = factor(as.integer(site)),
    time    = factor(as.integer(time)),
    arm     = as.numeric(as.integer(trt)),
    out1    = as.numeric(out_cont_1),   # LOS / effect outcome
    out2    = as.numeric(out_cont_3)    # cost in original units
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
# 3) Kendra-style EM (cluster + cluster-period random intercepts)
#    ORIGINAL simulation logic preserved
# =========================================================

# ---- helper: sparse block-diagonal from list of same-size dense matrices ----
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
# 4) Real-data wrapper for EM-Kendra
# =========================================================
fit_em_kendra_real <- function(dat, lambda = 1000, alpha = 0.05,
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
  
  # Kendra fixed effects:
  # keep SAME RHS across two outcomes: arm + time + site
  form1 <- out1        ~ arm + time + site + (1 | cluster) + (1 | cluster.period)
  form2 <- out2_scaled ~ arm + time + site + (1 | cluster) + (1 | cluster.period)
  
  fm1 <- tryCatch(
    suppressWarnings(lmer(form1, data = dat, REML = FALSE)),
    error = function(e) e
  )
  fm2 <- tryCatch(
    suppressWarnings(lmer(form2, data = dat, REML = FALSE)),
    error = function(e) e
  )
  
  if (inherits(fm1, "error") || inherits(fm2, "error")) {
    return(list(ok = FALSE, msg = "Initial lmer failed",
                dLOS = NA_real_, dE = NA_real_, dC = NA_real_,
                inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
                em = NULL))
  }
  
  em <- tryCatch(
    EM.estim_cluster_cp(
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
    return(list(ok = FALSE, msg = paste("EM_Kendra failed:", conditionMessage(em)),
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
  
  nvar <- length(fixef(fm1))
  arm_idx <- which(names(fixef(fm1)) == "arm")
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
# 5) ICC / rho extractor for NESTED exchangeable (Kendra)
# =========================================================
calc_rho_nested_exchangeable <- function(SigmaPhi, SigmaPsi, SigmaE, cost_scale = 1) {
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
# Run
# =========================================================
set.seed(SEED0)

cat("\n=== FIT: EM-Kendra (real data) ===\n")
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
  cat("iter:   ", res$em$iter, "\n")
  cat("loglik: ", res$em$loglik, "\n")
  cat("SEcheck:", res$em$SEcheck, "\n")
  if (!is.null(res$em$info)) {
    cat("n_clusters:         ", res$em$info$n_clusters, "\n")
    cat("n_cluster_periods:  ", res$em$info$n_cluster_periods, "\n")
    cat("t_max:              ", res$em$info$t_max, "\n")
    cat("nperiods by cluster:", paste(res$em$info$nperiods, collapse = ", "), "\n")
  }
} else {
  cat("\n--- EM diagnostics ---\n")
  cat("EM object unavailable.\n")
  cat("msg:", res$msg, "\n")
}

cat("\n--- Treatment effects (arm coefficient) ---\n")
cat("dLOS (raw effect outcome):", res$dLOS, "\n")
cat("dE   (health gain = -dLOS):", res$dE, "\n")
cat("dC   (cost, ORIGINAL units):", res$dC, "\n")

cat("\n--- INB (lambda * dE - dC) ---\n")
print(c(inb = res$inb, se = res$se, ci_l = res$ci_l, ci_u = res$ci_u))

# =========================================================
# Report ICC/rho from Kendra EM
# =========================================================
if (!is.null(res$em)) {
  SigmaPhi_hat <- res$em$theta$SigmaPhi
  SigmaPsi_hat <- res$em$theta$SigmaPsi
  SigmaE_hat   <- res$em$theta$SigmaE
  
  rho_hat <- calc_rho_nested_exchangeable(
    SigmaPhi_hat, SigmaPsi_hat, SigmaE_hat,
    cost_scale = COST_SCALE
  )
  
  cat("\n--- ICC / rho (Nested exchangeable; Kendra) ---\n")
  print(rho_hat)
} else {
  cat("\n--- ICC / rho ---\n")
  cat("Not available (EM failed).\n")
}

cat("\nDONE.\n")

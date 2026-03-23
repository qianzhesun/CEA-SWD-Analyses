#!/usr/bin/env Rscript

# =========================================================
#  Incomplete Stepped-Wedge CEA Simulation
#  Kendra incomplete EM only
#
#  Incomplete design matches the figure exactly:
#    clusters  1-10 : 0 1 1 NA
#    clusters 11-15 : 0 0 1 NA
#    clusters 16-20 : NA 0 1 1
#    clusters 21-30 : NA 0 0 1
#
#  Per replicate:
#    1) MLM_EM_Kendra_incomplete  -> model-based SE (Hessian)
#    2) also returns fitted ICC / rho parameters
#
#  Output: one RDS per SLURM array task into OUT_DIR
# =========================================================

suppressPackageStartupMessages({
  library(MASS)
  library(lme4)
  library(Matrix)
  library(numDeriv)
  if (!requireNamespace("scmSpillover", quietly = TRUE)) {
    stop("Package 'scmSpillover' not installed. Please install it before submitting jobs.")
  }
  library(scmSpillover)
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

TASK_ID  <- get_task_id()
TASK_CNT <- get_task_cnt()

NSIM_TOT <- as.integer(get_arg_num("--nsim_total", 2000))
SEED0    <- as.integer(get_arg_num("--seed0", 1))
LAMBDA   <- as.numeric(get_arg_num("--lambda", 1000))
ALPHA    <- as.numeric(get_arg_num("--alpha", 0.05))

MAXITER  <- as.integer(get_arg_num("--maxiter", 500))
EPSILON  <- as.numeric(get_arg_num("--epsilon", 1e-4))

OUT_DIR  <- get_arg_str("--out_dir", "/gpfs/gibbs/project/li_fan/qs78/CEA-SWD-Project/Final_version/rds_out_incomplete_kendra")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("[INFO] Task %d/%d | nsim_total=%d | seed0=%d | lambda=%.1f | alpha=%.3f\n",
            TASK_ID, TASK_CNT, NSIM_TOT, SEED0, LAMBDA, ALPHA))
cat(sprintf("[INFO] maxiter=%d | epsilon=%.3e\n", MAXITER, EPSILON))
cat("[INFO] Output dir:", normalizePath(OUT_DIR), "\n")

# =========================================================
# 1) True rho vector
# =========================================================
true_rho_vec <- function(datagen_args) {
  c(
    rho0E  = datagen_args$rho0E,
    rho1E  = datagen_args$rho1E,
    rho0C  = datagen_args$rho0C,
    rho1C  = datagen_args$rho1C,
    rho0EC = datagen_args$rho0EC,
    rho1EC = datagen_args$rho1EC,
    rho2EC = datagen_args$rho2EC
  )
}

# =========================================================
# 2) Recover rho from fitted Kendra covariance components
# =========================================================
calc_rho_from_kendra <- function(SigmaPhi, SigmaPsi, SigmaE) {
  stopifnot(is.matrix(SigmaPhi), is.matrix(SigmaPsi), is.matrix(SigmaE))
  stopifnot(all(dim(SigmaPhi) == c(2, 2)))
  stopifnot(all(dim(SigmaPsi) == c(2, 2)))
  stopifnot(all(dim(SigmaE)   == c(2, 2)))
  
  SigmaTot <- SigmaPhi + SigmaPsi + SigmaE
  
  rho0E <- (SigmaPhi[1,1] + SigmaPsi[1,1]) / SigmaTot[1,1]
  rho1E <-  SigmaPhi[1,1] / SigmaTot[1,1]
  
  rho0C <- (SigmaPhi[2,2] + SigmaPsi[2,2]) / SigmaTot[2,2]
  rho1C <-  SigmaPhi[2,2] / SigmaTot[2,2]
  
  denom_ec <- sqrt(SigmaTot[1,1] * SigmaTot[2,2])
  
  rho1EC <-  SigmaPhi[1,2] / denom_ec
  rho0EC <- (SigmaPhi[1,2] + SigmaPsi[1,2]) / denom_ec
  rho2EC <- (SigmaPhi[1,2] + SigmaPsi[1,2] + SigmaE[1,2]) / denom_ec
  
  c(
    rho0E  = as.numeric(rho0E),
    rho1E  = as.numeric(rho1E),
    rho0C  = as.numeric(rho0C),
    rho1C  = as.numeric(rho1C),
    rho0EC = as.numeric(rho0EC),
    rho1EC = as.numeric(rho1EC),
    rho2EC = as.numeric(rho2EC)
  )
}

# =========================================================
# 3) Incomplete DGP: exact 30-cluster schedule as figure
# =========================================================
datagen_incomplete_30 <- function(
    n = 30, m = 10, K = 2,
    r,
    rho0E, rho1E,
    rho0C, rho1C,
    rho0EC, rho1EC, rho2EC,
    eff, time.eff
) {
  
  stopifnot(K == 2)
  stopifnot(n == 30)
  
  nperiods <- 4L
  if (length(time.eff) != K * (nperiods - 1)) {
    stop("For 4 periods and K=2, length(time.eff) must be 6.")
  }
  
  cv <- 0
  
  # ---- marginal SDs ----
  sigma_E <- 1
  sigma_C <- sigma_E / r
  sigma_E_sq <- sigma_E^2
  sigma_C_sq <- sigma_C^2
  
  # ---- reconstruct variance components from ICC notation ----
  s2_bE <- rho1E * sigma_E_sq
  s2_sE <- (rho0E - rho1E) * sigma_E_sq
  s2_eE <- (1 - rho0E) * sigma_E_sq
  
  s2_bC <- rho1C * sigma_C_sq
  s2_sC <- (rho0C - rho1C) * sigma_C_sq
  s2_eC <- (1 - rho0C) * sigma_C_sq
  
  s_bEC <- rho1EC * sigma_E * sigma_C
  s_sEC <- (rho0EC - rho1EC) * sigma_E * sigma_C
  s_eEC <- (rho2EC - rho0EC) * sigma_E * sigma_C
  
  Sigma_b <- matrix(c(s2_bE, s_bEC,
                      s_bEC, s2_bC), 2, 2, byrow = TRUE)
  
  Sigma_s <- matrix(c(s2_sE, s_sEC,
                      s_sEC, s2_sC), 2, 2, byrow = TRUE)
  
  Sigma_e <- matrix(c(s2_eE, s_eEC,
                      s_eEC, s2_eC), 2, 2, byrow = TRUE)
  
  if (cv > 0) {
    kappa <- 1 / cv^2
    theta <- m * cv^2
    mj <- round(rgamma(n, shape = kappa, scale = theta))
  } else {
    mj <- rep(m, n)
  }
  
  total_n_complete <- sum(mj) * nperiods
  
  cluster <- rep(1:n, mj * nperiods)
  mjp <- rep(mj, each = nperiods)
  cluster.period <- rep(1:(n * nperiods), mjp)
  patid <- seq_len(total_n_complete)
  
  temp <- data.frame(
    patid = patid,
    cluster = cluster,
    cluster.period = cluster.period
  )
  
  # complete schedule before deleting structural-missing blocks
  # 1:10  -> 0 1 1 1
  # 11:15 -> 0 0 1 1
  # 16:20 -> 0 0 1 1
  # 21:30 -> 0 0 0 1
  trtSeq <- rbind(
    matrix(rep(c(0, 1, 1, 1), 10), ncol = 4, byrow = TRUE),
    matrix(rep(c(0, 0, 1, 1),  5), ncol = 4, byrow = TRUE),
    matrix(rep(c(0, 0, 1, 1),  5), ncol = 4, byrow = TRUE),
    matrix(rep(c(0, 0, 0, 1), 10), ncol = 4, byrow = TRUE)
  )
  if (nrow(trtSeq) != n) stop("Treatment schedule row mismatch.")
  
  time <- unlist(lapply(seq_along(mj), function(i) rep(0:(nperiods - 1), each = mj[i])))
  
  temp2 <- cbind(temp, time = time)
  temp2$arm <- 0L
  for (i in seq_len(nrow(temp2))) {
    temp2$arm[i] <- trtSeq[temp2$cluster[i], temp2$time[i] + 1]
  }
  
  for (i in 1:(nperiods - 1)) {
    temp2[[paste0("time.", i)]] <- as.integer(temp2$time == i)
  }
  
  mu <- rep(0, K)
  
  # individual residual
  epsilon <- MASS::mvrnorm(total_n_complete, mu = mu, Sigma = Sigma_e)
  
  # cluster RE
  g <- MASS::mvrnorm(n, mu = mu, Sigma = Sigma_b)
  gamma <- g[rep(seq_len(nrow(g)), mj * nperiods), , drop = FALSE]
  
  # cluster-period RE
  gp <- MASS::mvrnorm(n * nperiods, mu = mu, Sigma = Sigma_s)
  gammap <- gp[rep(seq_len(nrow(gp)), mjp), , drop = FALSE]
  
  # time effects
  time.effect <- rep(0, K)
  for (i in 1:(nperiods - 1)) {
    time.effect <- time.effect +
      matrix(temp2[[paste0("time.", i)]]) %*%
      matrix(time.eff[c(i, i + nperiods - 1)], nrow = 1)
  }
  
  # complete outcomes
  Y <- time.effect +
    matrix(temp2$arm) %*% matrix(eff, nrow = 1) +
    gamma + gammap + epsilon
  
  colnames(Y) <- paste0("out", seq_len(K))
  short_complete <- cbind(temp2, Y)
  
  # impose exact structural missingness
  # clusters 1:15 missing period 4 (time==3)
  # clusters 16:30 missing period 1 (time==0)
  drop_p1 <- short_complete$cluster %in% 16:30 & short_complete$time == 0
  drop_p4 <- short_complete$cluster %in% 1:15  & short_complete$time == 3
  keep <- !(drop_p1 | drop_p4)
  
  short <- short_complete[keep, , drop = FALSE]
  rownames(short) <- NULL
  
  # schedule table for checking
  sched <- matrix(NA_integer_, nrow = n, ncol = nperiods)
  for (cc in 1:n) {
    for (tt in 0:(nperiods - 1)) {
      rows_ct <- short_complete$cluster == cc & short_complete$time == tt
      if ((cc %in% 16:30 && tt == 0) || (cc %in% 1:15 && tt == 3)) {
        sched[cc, tt + 1] <- NA_integer_
      } else {
        sched[cc, tt + 1] <- unique(short_complete$arm[rows_ct])[1]
      }
    }
  }
  colnames(sched) <- paste0("period", 1:nperiods)
  rownames(sched) <- paste0("cluster", 1:n)
  
  list(
    short = short,
    short_complete = short_complete,
    schedule = sched,
    nperiods = nperiods,
    Sigma_b_true = Sigma_b,
    Sigma_s_true = Sigma_s,
    Sigma_e_true = Sigma_e
  )
}

# =========================================================
# 4) Helpers for Kendra incomplete EM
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

logdet2 <- function(S) {
  S <- as.matrix(S)
  as.numeric(determinant(S, logarithm = TRUE)$modulus)
}

# =========================================================
# 5) Incomplete Kendra EM
# =========================================================
EM.estim_cluster_cp_incomplete <- function(data, fm1, fm2, cluster, cluster.period,
                                           maxiter = 500, epsilon = 1e-4, verbose = FALSE) {
  
  K <- 2L
  
  # fixed effects / design
  beta1 <- as.numeric(fixef(fm1))
  beta2 <- as.numeric(fixef(fm2))
  if (length(beta1) != length(beta2)) stop("fm1 and fm2 must have same FE length.")
  nvar <- length(beta1)
  
  X <- lme4::getME(fm1, "X")
  colnames(X) <- names(fixef(fm1))
  
  Y <- cbind(model.response(model.frame(fm1)),
             model.response(model.frame(fm2)))
  
  if (nrow(X) != nrow(Y)) stop("X and Y row counts mismatch.")
  if (nrow(X) != nrow(data)) stop("data rows must match model frame rows.")
  
  # IDs
  clust_raw <- data[, paste(cluster)]
  cp_raw    <- data[, paste(cluster.period)]
  
  u_clust <- sort(unique(clust_raw))
  n <- length(u_clust)
  ID <- match(clust_raw, u_clust)
  
  cp_info <- unique(data.frame(clust = clust_raw, cp = cp_raw, stringsAsFactors = FALSE))
  cp_info$clust_id <- match(cp_info$clust, u_clust)
  cp_info <- cp_info[order(cp_info$clust_id, cp_info$cp), ]
  np <- nrow(cp_info)
  cp_info$cpid <- 1:np
  
  cp_lookup <- setNames(cp_info$cpid, as.character(cp_info$cp))
  IDp <- as.integer(cp_lookup[as.character(cp_raw)])
  
  m  <- as.integer(table(ID))
  mp <- as.integer(table(IDp))
  
  if (sum(m)  != nrow(X)) stop("sum(m) != nrow(X)")
  if (sum(mp) != nrow(X)) stop("sum(mp) != nrow(X)")
  
  X_by_cluster <- split(seq_len(nrow(X)), ID)
  
  # number of observed periods in each cluster
  nperiods <- as.integer(table(cp_info$clust_id))
  t_max    <- max(nperiods)
  
  # owner cluster of each cluster-period
  cID.period <- cp_info$clust_id
  
  # init variance comps from lmer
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
  
  # prebuild Zjj per cluster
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
      
      # cluster RE
      Zjj[row_block, 1:K] <- Diagonal(K)
      
      # cluster-period RE
      p_loc <- per_local[r]
      col_block <- (K + (p_loc - 1) * K + 1):(K + p_loc * K)
      Zjj[row_block, col_block] <- Diagonal(K)
    }
    Zjj_list[[j]] <- Zjj
  }
  
  # log-likelihood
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
    
    tmp <- 0
    
    for (j in seq_len(n)) {
      idx <- X_by_cluster[[j]]
      Yj <- Y[idx, , drop = FALSE]
      Xj <- X[idx, , drop = FALSE]
      
      residj <- Yj - cbind(Xj %*% beta1, Xj %*% beta2)
      obs <- as.numeric(t(residj))
      
      psizes <- mp[cID.period == j]
      
      # if within this cluster, all observed periods have same size, use faster branch
      if (length(psizes) > 0 && all(psizes == psizes[1])) {
        t_j <- nperiods[j]
        N   <- psizes[1]
        InvS2E_loc <- scmSpillover::safe_solve(SigmaE, tol = 1e-10)
        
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
        # unbalanced branch
        bdiag_s  <- matrix(0, nrow = 2 * sum(psizes), ncol = 2 * sum(psizes))
        last.row <- 0
        
        for (k in seq_len(nperiods[j])) {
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
  
  # EM iterations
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
      
      # cluster random effect
      ESSphi1[j, ]    <- Muj[1:K]
      ESSphi2[,, j]   <- Nuj[1:K, 1:K, drop = FALSE]
      
      # cluster-period random effects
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
    
    # convergence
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
  
  # Hessian-based SE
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
# 6) Wrapper: fit incomplete Kendra once and return ICC/rho
# =========================================================
fit_em_kendra_incomplete_once <- function(dat_short, lambda = 1000, alpha = 0.05,
                                          maxiter = 500, epsilon = 1e-4) {
  dat <- dat_short
  
  dat$cluster <- factor(dat$cluster)
  dat$time_f  <- factor(dat$time, levels = sort(unique(dat$time)))
  dat$cluster.period <- interaction(dat$cluster, dat$time, drop = TRUE)
  dat$arm <- as.numeric(dat$arm)
  
  dat <- dat[order(dat$cluster, dat$time, dat$cluster.period), ]
  rownames(dat) <- NULL
  
  form1 <- out1 ~ arm + time_f + (1 | cluster) + (1 | cluster.period)
  form2 <- out2 ~ arm + time_f + (1 | cluster) + (1 | cluster.period)
  
  blank_fail <- data.frame(
    model = "MLM_EM_Kendra_incomplete",
    inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
    rho0E = NA_real_, rho1E = NA_real_,
    rho0C = NA_real_, rho1C = NA_real_,
    rho0EC = NA_real_, rho1EC = NA_real_, rho2EC = NA_real_,
    ok = FALSE,
    stringsAsFactors = FALSE
  )
  
  fm1 <- tryCatch(
    suppressWarnings(lmer(form1, data = dat, REML = FALSE)),
    error = function(e) NULL
  )
  fm2 <- tryCatch(
    suppressWarnings(lmer(form2, data = dat, REML = FALSE)),
    error = function(e) NULL
  )
  
  if (is.null(fm1) || is.null(fm2)) return(blank_fail)
  
  em_fit <- tryCatch(
    EM.estim_cluster_cp_incomplete(
      data = dat,
      fm1 = fm1, fm2 = fm2,
      cluster = "cluster",
      cluster.period = "cluster.period",
      maxiter = maxiter, epsilon = epsilon, verbose = FALSE
    ),
    error = function(e) NULL
  )
  
  if (is.null(em_fit) || is.null(em_fit$theta$zeta)) return(blank_fail)
  
  zeta <- em_fit$theta$zeta
  Vtheta <- em_fit$Vtheta
  nvar <- length(fixef(fm1))
  
  idx1 <- 1:nvar
  idx2 <- (nvar + 1):(2 * nvar)
  
  arm_idx <- which(names(fixef(fm1)) == "arm")
  if (length(arm_idx) != 1L) return(blank_fail)
  
  beta1 <- zeta[idx1]
  beta2 <- zeta[idx2]
  
  dE <- as.numeric(beta1[arm_idx])
  dC <- as.numeric(beta2[arm_idx])
  inb <- lambda * dE - dC
  
  rho_hat <- calc_rho_from_kendra(
    SigmaPhi = em_fit$theta$SigmaPhi,
    SigmaPsi = em_fit$theta$SigmaPsi,
    SigmaE   = em_fit$theta$SigmaE
  )
  
  if (is.null(Vtheta) || any(!is.finite(Vtheta)) || any(dim(Vtheta) < 2 * nvar)) {
    return(data.frame(
      model = "MLM_EM_Kendra_incomplete",
      inb = inb, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
      rho0E = rho_hat["rho0E"], rho1E = rho_hat["rho1E"],
      rho0C = rho_hat["rho0C"], rho1C = rho_hat["rho1C"],
      rho0EC = rho_hat["rho0EC"], rho1EC = rho_hat["rho1EC"], rho2EC = rho_hat["rho2EC"],
      ok = TRUE,
      stringsAsFactors = FALSE
    ))
  }
  
  V11 <- Vtheta[idx1, idx1, drop = FALSE]
  V22 <- Vtheta[idx2, idx2, drop = FALSE]
  V12 <- Vtheta[idx1, idx2, drop = FALSE]
  
  vE  <- as.numeric(V11[arm_idx, arm_idx])
  vC  <- as.numeric(V22[arm_idx, arm_idx])
  cEC <- as.numeric(V12[arm_idx, arm_idx])
  
  var_inb <- lambda^2 * vE + vC - 2 * lambda * cEC
  se <- sqrt(pmax(var_inb, 0))
  z <- qnorm(1 - alpha / 2)
  
  data.frame(
    model = "MLM_EM_Kendra_incomplete",
    inb = inb,
    se = se,
    ci_l = inb - z * se,
    ci_u = inb + z * se,
    rho0E = rho_hat["rho0E"], rho1E = rho_hat["rho1E"],
    rho0C = rho_hat["rho0C"], rho1C = rho_hat["rho1C"],
    rho0EC = rho_hat["rho0EC"], rho1EC = rho_hat["rho1EC"], rho2EC = rho_hat["rho2EC"],
    ok = is.finite(inb) && is.finite(rho_hat["rho0E"]),
    stringsAsFactors = FALSE
  )
}

# =========================================================
# 7) Chunk simulation indexes
# =========================================================
all_ids <- seq_len(NSIM_TOT)
my_ids <- all_ids[((all_ids - 1) %% TASK_CNT + 1) == TASK_ID]

cat(sprintf("[INFO] Task %d handles %d replicates (%d..%d subset).\n",
            TASK_ID, length(my_ids), min(my_ids), max(my_ids)))

# =========================================================
# 8) Scenario
# =========================================================
datagen_args <- list(
  n = 30,
  m = 30,
  r = 0.025,
  
  rho0E = 0.01,
  rho1E = 0.005,
  
  rho0C = 0.01,
  rho1C = 0.005,
  
  rho0EC = 0.004,
  rho1EC = 0.002,
  rho2EC = 0.5,
  
  eff      = c(1, 40),
  time.eff = c(0, 1, 2, 0, 1, 2)
)

inb_true <- LAMBDA * datagen_args$eff[1] - datagen_args$eff[2]
rho_true <- true_rho_vec(datagen_args)

# =========================================================
# 9) Run chunk
# =========================================================
set.seed(SEED0 + TASK_ID)
results <- vector("list", length(my_ids))

for (k in seq_along(my_ids)) {
  i <- my_ids[k]
  seed_i <- SEED0 + i
  set.seed(seed_i)
  
  dgo <- try(do.call(datagen_incomplete_30, datagen_args), silent = TRUE)
  if (inherits(dgo, "try-error")) {
    results[[k]] <- data.frame(
      iter = i,
      model = "MLM_EM_Kendra_incomplete",
      inb = NA_real_,
      se = NA_real_,
      ci_l = NA_real_,
      ci_u = NA_real_,
      rho0E = NA_real_,
      rho1E = NA_real_,
      rho0C = NA_real_,
      rho1C = NA_real_,
      rho0EC = NA_real_,
      rho1EC = NA_real_,
      rho2EC = NA_real_,
      ok = FALSE,
      stringsAsFactors = FALSE
    )
    next
  }
  
  tab <- fit_em_kendra_incomplete_once(
    dgo$short,
    lambda = LAMBDA,
    alpha = ALPHA,
    maxiter = MAXITER,
    epsilon = EPSILON
  )
  
  tab$iter <- i
  tab <- tab[, c("iter", "model", "inb", "se", "ci_l", "ci_u",
                 "rho0E", "rho1E", "rho0C", "rho1C", "rho0EC", "rho1EC", "rho2EC",
                 "ok")]
  results[[k]] <- tab
  
  if (k %% max(1, length(my_ids) %/% 10) == 0) {
    cat(sprintf("[INFO] progress: %d/%d (iter=%d)\n", k, length(my_ids), i))
  }
}

res_df <- do.call(rbind, results)

# optional quick chunk-level summary
summarize_rho_chunk <- function(res_df, truth) {
  params <- names(truth)
  out <- lapply(params, function(p) {
    est <- res_df[[p]]
    data.frame(
      param = p,
      true = truth[p],
      mean_est = mean(est, na.rm = TRUE),
      bias = mean(est, na.rm = TRUE) - truth[p],
      rmse = sqrt(mean((est - truth[p])^2, na.rm = TRUE))
    )
  })
  do.call(rbind, out)
}

rho_chunk_summary <- summarize_rho_chunk(res_df, rho_true)

# =========================================================
# 10) Save RDS for this chunk
# =========================================================
out_file <- file.path(OUT_DIR, sprintf("chunk_task%03d_of%03d.rds", TASK_ID, TASK_CNT))
tmp <- paste0(out_file, ".tmp")

saveRDS(list(
  meta = list(
    task_id = TASK_ID,
    task_cnt = TASK_CNT,
    nsim_total = NSIM_TOT,
    seed0 = SEED0,
    lambda = LAMBDA,
    alpha = ALPHA,
    maxiter = MAXITER,
    epsilon = EPSILON,
    inb_true = inb_true,
    rho_true = rho_true,
    datagen_args = datagen_args,
    design = "incomplete_30cluster_exact_figure",
    model = "MLM_EM_Kendra_incomplete"
  ),
  results = res_df,
  rho_chunk_summary = rho_chunk_summary
), file = tmp)

file.rename(tmp, out_file)
cat("[INFO] Saved:", out_file, "\n")


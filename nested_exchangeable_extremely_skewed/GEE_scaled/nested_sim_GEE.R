#!/usr/bin/env Rscript

# =========================================================
#  Stepped-Wedge CEA — Scaled GEE with Skewed Costs
#  Scenario 3: Nested Exchangeable DGP
#
#  DGP:
#    Effect = Normal
#    Cost   = Log-normal on original monetary scale
#
#  Per replicate (same dataset):
#    GEE-IND  -> CR3 robust + Naive(model-based) SE
#    GEE-EXCH -> CR3 robust + Naive(model-based) SE
#
#  NOTE:
#    GEE is fitted on standardized stacked outcomes using
#      sigma_E = 1
#      sigma_C = 1/r
#    and estimates/covariances are transformed back to the
#    original Effect/Cost scales before calculating INMB.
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
})

options(contrasts = c("contr.treatment", "contr.poly"))

# -----------------------------------
# 0) Helpers: CLI & SLURM
# -----------------------------------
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

OUT_DIR <- get_arg_str(
  "--out_dir",
  "/home/qs78/project_pi_fl426/qs78/CEA-SWD-Project/Submission_version/scenario3_skewed_lognormal/nested_exchangeable/scaled_GEE/logvar=1.0_rho0E=0.05_rho0C=0.05_rho2EC=0.5_CAC=0.5_I=16_J=5_r=0.025/rds_out"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat(sprintf(
  "[INFO] Task %d/%d | nsim_total=%d | seed0=%d | lambda=%.1f | alpha=%.3f\n",
  TASK_ID, TASK_CNT, NSIM_TOT, SEED0, LAMBDA, ALPHA
))
cat("[INFO] Output dir:", normalizePath(OUT_DIR, mustWork = FALSE), "\n")

# -----------------------------------
# 1) Data generator
#    Nested Exchangeable + Skewed Cost
# -----------------------------------
datagen <- function(n, m, K = 2,
                    r,
                    rho0E, rho1E,
                    rho0C, rho1C,
                    rho0EC, rho1EC, rho2EC,
                    eff, time.eff,
                    cost_logvar, cost_mean0) {
  
  stopifnot(K == 2)
  if ((length(time.eff) %% K) != 0)
    stop("length(time.eff) must be K*(nperiods-1)")
  if (!is.finite(r) || r <= 0)
    stop("r must be positive.")
  if (!is.finite(cost_logvar) || cost_logvar <= 0)
    stop("cost_logvar must be positive.")
  if (!is.finite(cost_mean0) || cost_mean0 <= 0)
    stop("cost_mean0 must be positive.")
  if (!(0 <= rho1E && rho1E <= rho0E && rho0E < 1))
    stop("Require 0 <= rho1E <= rho0E < 1.")
  if (!(0 <= rho1C && rho1C <= rho0C && rho0C < 1))
    stop("Require 0 <= rho1C <= rho0C < 1.")
  
  cv <- 0
  
  # ---- Marginal Effect scale ----
  sigma_E <- 1
  sigma_E_sq <- sigma_E^2
  
  # ---- Log-normal Cost properties ----
  # For C = mean_C * exp(L - cost_logvar/2),
  # Var(C)/E(C)^2 = exp(cost_logvar)-1.
  cost_var_factor <- expm1(cost_logvar)
  cost_cv <- sqrt(cost_var_factor)
  
  # ---- Effect variance components ----
  # rho0E = (sigma_bE^2 + sigma_sE^2) / sigma_E^2
  # rho1E = sigma_bE^2 / sigma_E^2
  s2_bE <- rho1E * sigma_E_sq
  s2_sE <- (rho0E - rho1E) * sigma_E_sq
  s2_eE <- (1 - rho0E) * sigma_E_sq
  
  # ---- Latent log-Cost variance components ----
  # Corr(Ca,Cb) = {exp(q)-1}/{exp(cost_logvar)-1}
  # These choices preserve rho0C and rho1C on original Cost scale.
  s2_bC <- log1p(rho1C * cost_var_factor)
  s2_bC_plus_sC <- log1p(rho0C * cost_var_factor)
  s2_sC <- s2_bC_plus_sC - s2_bC
  s2_eC <- cost_logvar - s2_bC_plus_sC
  
  # ---- Effect-Cost covariance components ----
  # Corr(E,C) = Cov(E,L) / {sigma_E * sqrt(exp(cost_logvar)-1)}
  s_bEC <- rho1EC * sigma_E * cost_cv
  s_sEC <- (rho0EC - rho1EC) * sigma_E * cost_cv
  s_eEC <- (rho2EC - rho0EC) * sigma_E * cost_cv
  
  # ---- Joint covariance matrices ----
  Sigma_b <- matrix(c(
    s2_bE, s_bEC,
    s_bEC, s2_bC
  ), 2, 2, byrow = TRUE)
  
  Sigma_s <- matrix(c(
    s2_sE, s_sEC,
    s_sEC, s2_sC
  ), 2, 2, byrow = TRUE)
  
  Sigma_e <- matrix(c(
    s2_eE, s_eEC,
    s_eEC, s2_eC
  ), 2, 2, byrow = TRUE)
  
  check_covariance <- function(S, name, tol = 1e-10) {
    if (any(!is.finite(S)))
      stop(name, " contains non-finite entries.")
    
    eig <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
    if (min(eig) < -tol) {
      stop(
        name, " is not positive semidefinite; eigenvalues = ",
        paste(signif(eig, 8), collapse = ", ")
      )
    }
  }
  
  check_covariance(Sigma_b, "Sigma_b")
  check_covariance(Sigma_s, "Sigma_s")
  check_covariance(Sigma_e, "Sigma_e")
  
  # ---- Generate one dataset ----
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
    
    # Cluster and cluster-period indices
    cluster <- rep(1:n, mj * nperiods)
    mjp <- rep(mj, each = nperiods)
    cluster.period <- rep(1:(n * nperiods), mjp)
    
    patid <- seq_len(n)
    temp <- as.data.frame(cbind(patid, cluster, cluster.period))
    
    # Stepped-wedge allocation
    trtSeq <- matrix(0, nperiods - 1, nperiods)
    trtSeq[upper.tri(trtSeq)] <- 1
    
    seq_counts <- rep(n / (nperiods - 1), nperiods - 1)
    if (sum(seq_counts) != n)
      stop("invalid randomization scheme")
    
    trtSeq <- trtSeq[
      rep(1:nrow(trtSeq), seq_counts),
      ,
      drop = FALSE
    ]
    
    # Period vector
    time <- integer(0)
    for (i in seq_along(mj)) {
      time <- c(time, rep(0:(nperiods - 1), each = mj[i]))
    }
    
    temp2 <- as.data.frame(cbind(temp, time))
    
    # Treatment indicator
    temp2$arm <- 0
    for (i in seq_len(nrow(temp2))) {
      temp2$arm[i] <- trtSeq[
        temp2$cluster[i],
        temp2$time[i] + 1
      ]
    }
    
    # Period dummies
    for (i in 1:(nperiods - 1)) {
      temp2[, paste0("time.", i)] <- ifelse(temp2$time == i, 1, 0)
    }
    
    DATA <- temp2[rep(1:nrow(temp2), each = K), ]
    mu <- rep(0, K)
    
    # Individual residual
    epsilon <- MASS::mvrnorm(
      n = nrow(temp2),
      mu = mu,
      Sigma = Sigma_e
    )
    
    # Cluster random effect b_i
    g <- MASS::mvrnorm(
      n = n,
      mu = mu,
      Sigma = Sigma_b
    )
    gamma <- g[
      rep(1:nrow(g), mj * nperiods),
      ,
      drop = FALSE
    ]
    
    # Cluster-period random effect s_ij
    gp <- MASS::mvrnorm(
      n = n * nperiods,
      mu = mu,
      Sigma = Sigma_s
    )
    gammap <- gp[
      rep(1:nrow(gp), mjp),
      ,
      drop = FALSE
    ]
    
    # Period effects
    time.effect <- matrix(0, nrow = nrow(temp2), ncol = K)
    
    for (i in 1:(nperiods - 1)) {
      time.effect <- time.effect +
        matrix(temp2[, paste0("time.", i)]) %*%
        matrix(
          time.eff[c(i, i + nperiods - 1)],
          nrow = 1
        )
    }
    
    # Marginal means on original scales
    mean_E <- time.effect[, 1] + temp2$arm * eff[1]
    mean_C <- cost_mean0 + time.effect[, 2] + temp2$arm * eff[2]
    
    if (any(!is.finite(mean_C)) || any(mean_C <= 0))
      stop("All marginal Cost means must be positive.")
    
    # Effect remains normal
    out1 <- mean_E +
      gamma[, 1] +
      gammap[, 1] +
      epsilon[, 1]
    
    # Latent normal log-Cost component
    latent_cost <- gamma[, 2] +
      gammap[, 2] +
      epsilon[, 2]
    
    # Log-normal Cost on original monetary scale
    # The correction guarantees E(Cost | arm,period) = mean_C.
    out2 <- mean_C * exp(
      latent_cost - 0.5 * cost_logvar
    )
    
    Y <- cbind(out1 = out1, out2 = out2)
    
    Yc <- as.vector(t(Y))
    label <- rep(1:K, times = nrow(Y))
    
    full <- data.frame(cbind(DATA, Yc, label))
    short <- cbind(temp2, Y)
    
    list(
      long = full,
      short = short,
      nperiods = nperiods
    )
  }
  
  datagen_cont(
    n = n,
    m = m,
    K = K,
    cv = cv,
    Sigma_b = Sigma_b,
    Sigma_s = Sigma_s,
    Sigma_e = Sigma_e,
    eff = eff,
    time.eff = time.eff,
    cost_logvar = cost_logvar,
    cost_mean0 = cost_mean0
  )
}

# -----------------------------------
# 2) Design builder
#    SAME scaled GEE analysis
# -----------------------------------
build_long_design <- function(df_long, sigma_E, sigma_C) {
  df_long$label <- factor(
    df_long$label,
    levels = c(1, 2),
    labels = c("effect", "cost")
  )
  
  df_long$yL <- df_long$Yc
  df_long$arm <- as.numeric(df_long$arm)
  df_long$time_f <- factor(df_long$time)
  
  # Fixed reference scaling
  df_long$scale_sd <- ifelse(
    df_long$label == "effect",
    sigma_E,
    sigma_C
  )
  df_long$y_std <- df_long$yL / df_long$scale_sd
  
  # Outcome-specific period and treatment effects
  fe_std <- y_std ~ label * time_f + arm * label
  
  df_long$cons1 <- as.numeric(df_long$label == "effect")
  df_long$cons2 <- as.numeric(df_long$label == "cost")
  
  list(
    df = df_long,
    form_fe_std = fe_std,
    sigma_E = sigma_E,
    sigma_C = sigma_C
  )
}

# -----------------------------------
# 3) Extract treatment contrasts
#    Back-transform to ORIGINAL scale
# -----------------------------------
extract_treat_contrasts_scaled <- function(beta_std, V_std, names_beta,
                                           sigma_E, sigma_C) {
  
  arm_idx <- which(names_beta %in% c("arm"))
  int_idx <- which(names_beta %in% c(
    "arm:label.cost",
    "arm:labelcost",
    "label.cost:arm",
    "labelcost:arm"
  ))
  
  if (!length(arm_idx))
    stop("The 'arm' main-effect was not found.")
  
  L_eff <- rep(0, length(beta_std))
  L_eff[arm_idx] <- 1
  
  L_cost <- rep(0, length(beta_std))
  L_cost[arm_idx] <- 1
  if (length(int_idx)) L_cost[int_idx] <- 1
  
  # Standardized scale
  b_eff_std <- as.numeric(crossprod(L_eff, beta_std))
  b_cost_std <- as.numeric(crossprod(L_cost, beta_std))
  
  var_eff_std <- as.numeric(t(L_eff) %*% V_std %*% L_eff)
  var_cost_std <- as.numeric(t(L_cost) %*% V_std %*% L_cost)
  cov_ce_std <- as.numeric(t(L_cost) %*% V_std %*% L_eff)
  
  # Original scale
  b_eff <- sigma_E * b_eff_std
  b_cost <- sigma_C * b_cost_std
  
  var_eff <- sigma_E^2 * var_eff_std
  var_cost <- sigma_C^2 * var_cost_std
  cov_ce <- sigma_C * sigma_E * cov_ce_std
  
  list(
    b_cost = b_cost,
    b_eff = b_eff,
    var_cost = var_cost,
    var_eff = var_eff,
    cov_ce = cov_ce
  )
}

# -----------------------------------
# 4) GEE covariance helpers
# -----------------------------------
get_vcov_naive_geeglm_raw <- function(gee) {
  if (!is.null(gee$geese) && !is.null(gee$geese$vbeta.naiv)) {
    return(gee$geese$vbeta.naiv)
  }
  NULL
}

align_vcov_to_coef <- function(V, nm) {
  if (is.null(V)) return(NULL)
  
  if (is.null(dim(V)) ||
      nrow(V) != length(nm) ||
      ncol(V) != length(nm)) {
    return(NULL)
  }
  
  if (is.null(dimnames(V))) dimnames(V) <- list(nm, nm)
  
  V[nm, nm, drop = FALSE]
}

# -----------------------------------
# 5) Scaled GEE — Independence
# -----------------------------------
fit_gee_ind_cr3 <- function(df_long, form_fe_std, sigma_E, sigma_C) {
  
  gee <- tryCatch(
    geeglm(
      form_fe_std,
      id = df_long$cluster,
      data = df_long,
      family = gaussian(),
      corstr = "independence"
    ),
    error = function(e) NULL
  )
  
  if (is.null(gee)) return(NULL)
  
  nm <- names(coef(gee))
  
  # CR3 covariance on standardized scale
  V_cr3_std <- tryCatch(
    vcovCR(
      gee,
      cluster = df_long$cluster,
      type = "CR3"
    ),
    error = function(e) NULL
  )
  
  V_cr3_std <- align_vcov_to_coef(
    V_cr3_std,
    nm
  )
  
  if (is.null(V_cr3_std)) return(NULL)
  
  # Naive/model-based covariance on standardized scale
  V_naive_std <- get_vcov_naive_geeglm_raw(gee)
  V_naive_std <- align_vcov_to_coef(
    V_naive_std,
    nm
  )
  
  if (is.null(V_naive_std)) return(NULL)
  
  beta_std <- coef(gee)
  
  ext_cr3 <- extract_treat_contrasts_scaled(
    beta_std,
    V_cr3_std,
    nm,
    sigma_E,
    sigma_C
  )
  
  ext_naive <- extract_treat_contrasts_scaled(
    beta_std,
    V_naive_std,
    nm,
    sigma_E,
    sigma_C
  )
  
  list(
    cr3 = ext_cr3,
    naive = ext_naive
  )
}

# -----------------------------------
# 6) Scaled GEE — Exchangeable
# -----------------------------------
fit_gee_exch_cr3 <- function(df_long, form_fe_std, sigma_E, sigma_C) {
  
  gee <- tryCatch(
    geeglm(
      form_fe_std,
      id = df_long$cluster,
      data = df_long,
      family = gaussian(),
      corstr = "exchangeable"
    ),
    error = function(e) NULL
  )
  
  if (is.null(gee)) return(NULL)
  
  nm <- names(coef(gee))
  
  # CR3 covariance on standardized scale
  V_cr3_std <- tryCatch(
    vcovCR(
      gee,
      cluster = df_long$cluster,
      type = "CR3"
    ),
    error = function(e) NULL
  )
  
  V_cr3_std <- align_vcov_to_coef(
    V_cr3_std,
    nm
  )
  
  if (is.null(V_cr3_std)) return(NULL)
  
  # Naive/model-based covariance on standardized scale
  V_naive_std <- get_vcov_naive_geeglm_raw(gee)
  V_naive_std <- align_vcov_to_coef(
    V_naive_std,
    nm
  )
  
  if (is.null(V_naive_std)) return(NULL)
  
  beta_std <- coef(gee)
  
  ext_cr3 <- extract_treat_contrasts_scaled(
    beta_std,
    V_cr3_std,
    nm,
    sigma_E,
    sigma_C
  )
  
  ext_naive <- extract_treat_contrasts_scaled(
    beta_std,
    V_naive_std,
    nm,
    sigma_E,
    sigma_C
  )
  
  list(
    cr3 = ext_cr3,
    naive = ext_naive
  )
}

# -----------------------------------
# 7) INMB composer
# -----------------------------------
to_inb <- function(ext, lambda, alpha = 0.05) {
  if (is.null(ext)) {
    return(c(
      inb = NA_real_,
      se = NA_real_,
      ci_l = NA_real_,
      ci_u = NA_real_
    ))
  }
  
  inb <- lambda * ext$b_eff - ext$b_cost
  
  var_inb <- lambda^2 * ext$var_eff +
    ext$var_cost -
    2 * lambda * ext$cov_ce
  
  se <- sqrt(pmax(var_inb, 0))
  z <- qnorm(1 - alpha / 2)
  
  c(
    inb = inb,
    se = se,
    ci_l = inb - z * se,
    ci_u = inb + z * se
  )
}

# -----------------------------------
# 8) Single replicate
# -----------------------------------
eval_five_models_once <- function(dat, lambda = 1000, alpha = 0.05,
                                  sigma_E, sigma_C) {
  
  bd <- build_long_design(
    dat$long,
    sigma_E = sigma_E,
    sigma_C = sigma_C
  )
  
  # GEE independence
  g_ind <- fit_gee_ind_cr3(
    bd$df,
    bd$form_fe_std,
    sigma_E,
    sigma_C
  )
  
  if (is.null(g_ind)) {
    inb_gi_cr3 <- c(
      inb = NA_real_, se = NA_real_,
      ci_l = NA_real_, ci_u = NA_real_
    )
    inb_gi_naive <- inb_gi_cr3
  } else {
    inb_gi_cr3 <- to_inb(
      g_ind$cr3,
      lambda,
      alpha
    )
    inb_gi_naive <- to_inb(
      g_ind$naive,
      lambda,
      alpha
    )
  }
  
  # GEE exchangeable
  g_exc <- fit_gee_exch_cr3(
    bd$df,
    bd$form_fe_std,
    sigma_E,
    sigma_C
  )
  
  if (is.null(g_exc)) {
    inb_ge_cr3 <- c(
      inb = NA_real_, se = NA_real_,
      ci_l = NA_real_, ci_u = NA_real_
    )
    inb_ge_naive <- inb_ge_cr3
  } else {
    inb_ge_cr3 <- to_inb(
      g_exc$cr3,
      lambda,
      alpha
    )
    inb_ge_naive <- to_inb(
      g_exc$naive,
      lambda,
      alpha
    )
  }
  
  rbind(
    data.frame(
      model = "GEE-IND",
      inb = inb_gi_cr3["inb"],
      se = inb_gi_cr3["se"],
      ci_l = inb_gi_cr3["ci_l"],
      ci_u = inb_gi_cr3["ci_u"],
      se_naive = inb_gi_naive["se"],
      ci_l_naive = inb_gi_naive["ci_l"],
      ci_u_naive = inb_gi_naive["ci_u"]
    ),
    data.frame(
      model = "GEE-EXCH",
      inb = inb_ge_cr3["inb"],
      se = inb_ge_cr3["se"],
      ci_l = inb_ge_cr3["ci_l"],
      ci_u = inb_ge_cr3["ci_u"],
      se_naive = inb_ge_naive["se"],
      ci_l_naive = inb_ge_naive["ci_l"],
      ci_u_naive = inb_ge_naive["ci_u"]
    )
  )
}

# -----------------------------------
# 9) Chunk simulation indexes
# -----------------------------------
all_ids <- seq_len(NSIM_TOT)
my_ids <- all_ids[((all_ids - 1) %% TASK_CNT + 1) == TASK_ID]

if (length(my_ids) > 0) {
  cat(sprintf(
    "[INFO] Task %d handles %d replicates (%d..%d subset).\n",
    TASK_ID,
    length(my_ids),
    min(my_ids),
    max(my_ids)
  ))
} else {
  cat(sprintf(
    "[INFO] Task %d handles 0 replicates.\n",
    TASK_ID
  ))
}

# -----------------------------------
# 10) Main scenario
#     Nested exchangeable + skewed Cost
# -----------------------------------

# Master scale parameter
R_VALUE <- 0.025

# Fixed reference SDs used by scaled GEE
sigma_E_fix <- 1
sigma_C_fix <- sigma_E_fix / R_VALUE

# Log-normal Cost parameters
COST_LOGVAR <- 1.0
COST_CV <- sqrt(expm1(COST_LOGVAR))
COST_SKEWNESS <- (exp(COST_LOGVAR) + 2) * sqrt(expm1(COST_LOGVAR))

# Choose baseline mean so baseline Cost SD = 1/r
COST_REFERENCE_SD <- sigma_C_fix
COST_MEAN0 <- COST_REFERENCE_SD / COST_CV

# Treatment effects
EFFECT_TREATMENT_EFFECT <- 0.5 * sigma_E_fix
COST_TREATMENT_EFFECT <- 0.5 * sigma_C_fix

# Period effects
PERIOD_INDEX <- 1:4
EFFECT_PERIOD_EFFECTS <- 0.25 * sigma_E_fix * PERIOD_INDEX / 4
COST_PERIOD_EFFECTS <- 0.25 * sigma_C_fix * PERIOD_INDEX / 4

datagen_args <- list(
  n = 16,           # I = 16 clusters
  m = 50,           # m = 50 individuals/cluster-period
  r = R_VALUE,      # r = 0.025; reference sigma_C = 40
  
  rho0E = 0.05,     # within-period Effect ICC
  rho1E = 0.025,    # CAC * rho0E = 0.5 * 0.05
  
  rho0C = 0.05,     # original-scale within-period Cost ICC
  rho1C = 0.025,    # original-scale between-period Cost ICC
  
  rho0EC = 0.025,   # within-period Effect-Cost correlation
  rho1EC = 0.0125,  # between-period Effect-Cost correlation
  rho2EC = 0.5,     # individual-level Effect-Cost correlation
  
  eff = c(
    EFFECT_TREATMENT_EFFECT,
    COST_TREATMENT_EFFECT
  ),
  
  time.eff = c(
    EFFECT_PERIOD_EFFECTS,
    COST_PERIOD_EFFECTS
  ),
  
  cost_logvar = COST_LOGVAR,
  cost_mean0 = COST_MEAN0
)

inb_true <- LAMBDA * datagen_args$eff[1] - datagen_args$eff[2]

cat("\n")
cat("============================================\n")
cat("Scenario 3: Skewed-Cost Nested Exchangeable\n")
cat("============================================\n")
cat(sprintf("r                       = %.6f\n", R_VALUE))
cat(sprintf("Reference Effect SD     = %.4f\n", sigma_E_fix))
cat(sprintf("Reference Cost SD       = %.4f\n", sigma_C_fix))
cat(sprintf("Cost log-variance       = %.4f\n", COST_LOGVAR))
cat(sprintf("Cost CV                 = %.4f\n", COST_CV))
cat(sprintf("Cost skewness           = %.4f\n", COST_SKEWNESS))
cat(sprintf("Baseline Cost mean      = %.4f\n", COST_MEAN0))
cat(sprintf("Baseline Cost SD        = %.4f\n", COST_MEAN0 * COST_CV))
cat(sprintf("Effect treatment effect = %.4f\n", datagen_args$eff[1]))
cat(sprintf("Cost treatment effect   = %.4f\n", datagen_args$eff[2]))
cat(sprintf("True INMB               = %.4f\n", inb_true))
cat("============================================\n\n")

# -----------------------------------
# 11) Run simulation chunk
# -----------------------------------
set.seed(SEED0 + TASK_ID)
results <- vector("list", length(my_ids))

for (k in seq_along(my_ids)) {
  i <- my_ids[k]
  seed_i <- SEED0 + i
  set.seed(seed_i)
  
  # Generate skewed-Cost nested-exchangeable dataset
  dgo <- try(
    do.call(datagen, datagen_args),
    silent = TRUE
  )
  
  if (inherits(dgo, "try-error")) {
    results[[k]] <- data.frame(
      iter = i,
      model = c("GEE-IND", "GEE-EXCH"),
      inb = NA_real_,
      se = NA_real_,
      se_naive = NA_real_,
      ci_l = NA_real_,
      ci_u = NA_real_,
      ci_l_naive = NA_real_,
      ci_u_naive = NA_real_,
      ok = FALSE
    )
    next
  }
  
  # Fit same scaled GEE estimators
  tab <- tryCatch(
    eval_five_models_once(
      dgo,
      lambda = LAMBDA,
      alpha = ALPHA,
      sigma_E = sigma_E_fix,
      sigma_C = sigma_C_fix
    ),
    error = function(e) NULL
  )
  
  if (is.null(tab)) {
    results[[k]] <- data.frame(
      iter = i,
      model = c("GEE-IND", "GEE-EXCH"),
      inb = NA_real_,
      se = NA_real_,
      se_naive = NA_real_,
      ci_l = NA_real_,
      ci_u = NA_real_,
      ci_l_naive = NA_real_,
      ci_u_naive = NA_real_,
      ok = FALSE
    )
    next
  }
  
  tab$iter <- i
  
  tab$ok <- with(
    tab,
    is.finite(inb) &
      is.finite(se) &
      is.finite(ci_l) &
      is.finite(ci_u) &
      is.finite(se_naive) &
      is.finite(ci_l_naive) &
      is.finite(ci_u_naive)
  )
  
  results[[k]] <- tab[, c(
    "iter",
    "model",
    "inb",
    "se",
    "se_naive",
    "ci_l",
    "ci_u",
    "ci_l_naive",
    "ci_u_naive",
    "ok"
  )]
  
  if (k %% max(1, length(my_ids) %/% 10) == 0) {
    cat(sprintf(
      "[INFO] progress: %d/%d (iter=%d)\n",
      k,
      length(my_ids),
      i
    ))
  }
}

if (length(results) > 0) {
  res_df <- do.call(rbind, results)
} else {
  res_df <- data.frame(
    iter = integer(0),
    model = character(0),
    inb = numeric(0),
    se = numeric(0),
    se_naive = numeric(0),
    ci_l = numeric(0),
    ci_u = numeric(0),
    ci_l_naive = numeric(0),
    ci_u_naive = numeric(0),
    ok = logical(0)
  )
}

# -----------------------------------
# 12) Save RDS
# -----------------------------------
out_file <- file.path(
  OUT_DIR,
  sprintf(
    "chunk_task%03d_of%03d.rds",
    TASK_ID,
    TASK_CNT
  )
)

tmp <- paste0(out_file, ".tmp")

saveRDS(
  list(
    meta = list(
      task_id = TASK_ID,
      task_cnt = TASK_CNT,
      nsim_total = NSIM_TOT,
      seed0 = SEED0,
      lambda = LAMBDA,
      alpha = ALPHA,
      inb_true = inb_true,
      datagen_args = datagen_args,
      sigma_E = sigma_E_fix,
      sigma_C = sigma_C_fix,
      cost_logvar = COST_LOGVAR,
      cost_cv = COST_CV,
      cost_skewness = COST_SKEWNESS,
      cost_mean0 = COST_MEAN0,
      cost_reference_sd = COST_REFERENCE_SD,
      note = paste0(
        "Scenario 3 skewed-cost nested-exchangeable DGP; ",
        "Effect is normal and Cost is log-normal on the original monetary scale. ",
        "Scaled GEE analysis is unchanged from the normal-cost analysis. ",
        "Both outcomes are standardized using fixed reference SDs ",
        "(sigma_E=1, sigma_C=1/r). ",
        "CR3 and naive/model-based covariance matrices are computed on the ",
        "standardized stacked outcome and transformed back to the original ",
        "Effect/Cost scales before INMB calculation."
      )
    ),
    results = res_df
  ),
  file = tmp
)

if (!file.rename(tmp, out_file)) {
  stop("Failed to rename temporary output file: ", tmp)
}

cat("[INFO] Saved:", out_file, "\n")
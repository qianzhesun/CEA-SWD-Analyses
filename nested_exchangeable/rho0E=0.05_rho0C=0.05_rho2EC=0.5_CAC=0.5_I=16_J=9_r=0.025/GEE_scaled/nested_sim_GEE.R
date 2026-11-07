#!/usr/bin/env Rscript

# =========================================================
#  Stepped-Wedge CEA — Model Simulation (Chunk Runner)
#  Per replicate (same dataset):
#    2) GEE-IND_CR3              -> Naive(model-based)/CR3 robust SE
#    3) GEE-EXCH_CR3             -> Naive(model-based)/CR3 robust SE
#  NOTE: naive is computed on STANDARDIZED stacked outcome,
#        then transformed back to ORIGINAL scale for INB.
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
OUT_DIR    <- get_arg_str("--out_dir", "/gpfs/gibbs/project/li_fan/qs78/CEA-SWD-Project/Final_version/rds_out")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("[INFO] Task %d/%d | nsim_total=%d | seed0=%d | lambda=%.1f | alpha=%.3f\n",
            TASK_ID, TASK_CNT, NSIM_TOT, SEED0, LAMBDA, ALPHA))
cat("[INFO] Output dir:", normalizePath(OUT_DIR), "\n")

# -----------------------------------
# 1) Data generator (Nested Exchangeable DGP)
#   - cross-sectional SW-CRT
#   - bivariate (K=2): out1=Effect, out2=Cost
#   - random effects: cluster (b_i) + cluster-by-period (s_ij) + residual (e_ijk)
#   - ICC notation matches the table:
#       rho0E, rho1E, rho0C, rho1C, rho0EC, rho1EC, rho2EC
# -----------------------------------
datagen <- function(n, m, K = 2,
                    r,
                    rho0E, rho1E,
                    rho0C, rho1C,
                    rho0EC, rho1EC, rho2EC,
                    eff, time.eff) {

  stopifnot(K == 2)
  if ((length(time.eff) %% K) != 0) stop("length(time.eff) must be K*(nperiods-1)")

  cv <- 0
  # ---- 1) marginal SDs ----
  sigma_E <- 1
  sigma_C <- sigma_E / r
  sigma_E_sq <- sigma_E^2
  sigma_C_sq <- sigma_C^2

  # ---- 2) reconstruct variance components from ICC notation ----
  # Endpoint-specific:
  # rho0E = (sigma_bE^2 + sigma_sE^2) / sigma_E^2
  # rho1E = sigma_bE^2 / sigma_E^2
  # rho0C = (sigma_bC^2 + sigma_sC^2) / sigma_C^2
  # rho1C = sigma_bC^2 / sigma_C^2
  s2_bE <- rho1E * sigma_E_sq
  s2_sE <- (rho0E - rho1E) * sigma_E_sq
  s2_eE <- (1 - rho0E) * sigma_E_sq

  s2_bC <- rho1C * sigma_C_sq
  s2_sC <- (rho0C - rho1C) * sigma_C_sq
  s2_eC <- (1 - rho0C) * sigma_C_sq

  # Between-endpoint ICCs:
  # rho1EC = sigma_bEC / (sigma_E sigma_C)
  # rho0EC = (sigma_bEC + sigma_sEC) / (sigma_E sigma_C)
  # rho2EC = (sigma_bEC + sigma_sEC + sigma_eEC) / (sigma_E sigma_C)
  s_bEC <- rho1EC * sigma_E * sigma_C
  s_sEC <- (rho0EC - rho1EC) * sigma_E * sigma_C
  s_eEC <- (rho2EC - rho0EC) * sigma_E * sigma_C

  # ---- 3) build Sigma_b, Sigma_s, Sigma_e ----
  Sigma_b <- matrix(c(s2_bE, s_bEC,
                      s_bEC, s2_bC), 2, 2, byrow = TRUE)

  Sigma_s <- matrix(c(s2_sE, s_sEC,
                      s_sEC, s2_sC), 2, 2, byrow = TRUE)

  Sigma_e <- matrix(c(s2_eE, s_eEC,
                      s_eEC, s2_eC), 2, 2, byrow = TRUE)

  # ---- 4) data generation ----
  datagen_cont <- function(n, m, K, cv, Sigma_b, Sigma_s, Sigma_e, eff, time.eff) {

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
    epsilon <- MASS::mvrnorm(n * nperiods * m, mu = mu, Sigma = Sigma_e)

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

    # ---- add gammap ----
    Y <- time.effect + matrix(temp2$arm) %*% matrix(eff, nrow = 1) +
      gamma + gammap + epsilon

    colnames(Y) <- paste0("out", seq_len(K))

    Yc    <- as.vector(t(Y))
    label <- rep(1:K, times = nrow(Y))
    full  <- data.frame(cbind(DATA, Yc, label))
    short <- cbind(temp2, Y)

    list(long = full, short = short, nperiods = nperiods)
  }

  datagen_cont(n, m, K, cv, Sigma_b, Sigma_s, Sigma_e, eff, time.eff)
}



# -----------------------------------
# 2) Design builder (LONG) + STANDARDIZATION
# -----------------------------------
build_long_design <- function(df_long, sigma_E, sigma_C) {
  df_long$label  <- factor(df_long$label, levels = c(1, 2), labels = c("effect", "cost"))
  df_long$yL     <- df_long$Yc
  df_long$arm    <- as.numeric(df_long$arm)
  df_long$time_f <- factor(df_long$time)
  
  # === Standardize stacked outcome by outcome-specific marginal SDs ===
  df_long$scale_sd <- ifelse(df_long$label == "effect", sigma_E, sigma_C)
  df_long$y_std <- df_long$yL / df_long$scale_sd
  
  # FE: allow different period effects per outcome + different treat effect for effect vs cost
  fe_std <- y_std ~ label * time_f + arm * label
  
  df_long$cons1 <- as.numeric(df_long$label == "effect")
  df_long$cons2 <- as.numeric(df_long$label == "cost")
  
  list(df = df_long, form_fe_std = fe_std, sigma_E = sigma_E, sigma_C = sigma_C)
}

# -----------------------------------
# 3) Extract treatment contrasts (convert back to ORIGINAL scale)
# -----------------------------------
extract_treat_contrasts_scaled <- function(beta_std, V_std, names_beta,
                                           sigma_E, sigma_C) {
  
  arm_idx <- which(names_beta %in% c("arm"))
  int_idx <- which(names_beta %in% c("arm:label.cost", "arm:labelcost",
                                     "label.cost:arm", "labelcost:arm"))
  if (!length(arm_idx))
    stop("The 'arm' main-effect was not found.")
  
  L_eff  <- rep(0, length(beta_std)); L_eff[arm_idx] <- 1
  L_cost <- rep(0, length(beta_std)); L_cost[arm_idx] <- 1
  if (length(int_idx)) L_cost[int_idx] <- 1
  
  # In standardized fit:
  #   b_eff_std  estimates (b_eff_orig / sigma_E)
  #   b_cost_std estimates (b_cost_orig / sigma_C)
  b_eff_std  <- as.numeric(crossprod(L_eff,  beta_std))
  b_cost_std <- as.numeric(crossprod(L_cost, beta_std))
  
  var_eff_std  <- as.numeric(t(L_eff ) %*% V_std %*% L_eff )
  var_cost_std <- as.numeric(t(L_cost) %*% V_std %*% L_cost)
  cov_ce_std   <- as.numeric(t(L_cost) %*% V_std %*% L_eff )
  
  # Convert back to ORIGINAL scale
  b_eff  <- sigma_E * b_eff_std
  b_cost <- sigma_C * b_cost_std
  
  var_eff  <- (sigma_E^2) * var_eff_std
  var_cost <- (sigma_C^2) * var_cost_std
  cov_ce   <- (sigma_C * sigma_E) * cov_ce_std
  
  list(b_cost = b_cost, b_eff = b_eff,
       var_cost = var_cost, var_eff = var_eff, cov_ce = cov_ce)
}

# -----------------------------------
# 4) Safe getters for model-based (naive) and alignment helpers
# -----------------------------------
get_vcov_naive_geeglm_raw <- function(gee) {
  if (!is.null(gee$geese) && !is.null(gee$geese$vbeta.naiv)) {
    return(gee$geese$vbeta.naiv)
  }
  NULL
}

align_vcov_to_coef <- function(V, nm) {
  if (is.null(V)) return(NULL)
  if (is.null(dim(V)) || nrow(V) != length(nm) || ncol(V) != length(nm)) return(NULL)
  if (is.null(dimnames(V))) dimnames(V) <- list(nm, nm)
  V[nm, nm, drop = FALSE]
}

# -----------------------------------
# 5) GEE fits: compute CR3 + NAIVE(model-based) on STANDARDIZED scale,
#             then convert to ORIGINAL scale for INB
# -----------------------------------
fit_gee_ind_cr3 <- function(df_long, form_fe_std, sigma_E, sigma_C) {
  
  gee <- tryCatch(
    geeglm(form_fe_std,
           id = df_long$cluster,
           data = df_long,
           family = gaussian(),
           corstr = "independence"),
    error = function(e) NULL
  )
  if (is.null(gee)) return(NULL)
  
  nm <- names(coef(gee))
  
  # CR3 on standardized fit
  V_cr3_std <- tryCatch(
    vcovCR(gee, cluster = df_long$cluster, type = "CR3"),
    error = function(e) NULL
    #error = function(e) tryCatch(vcovCL(gee, cluster = df_long$cluster),
    #                             error = function(e2) NULL)
  )
  V_cr3_std <- align_vcov_to_coef(V_cr3_std, nm)
  if (is.null(V_cr3_std)) return(NULL)
  
  # NAIVE(model-based) on standardized fit
  V_naive_std <- get_vcov_naive_geeglm_raw(gee)
  V_naive_std <- align_vcov_to_coef(V_naive_std, nm)
  if (is.null(V_naive_std)) return(NULL)
  
  beta_std <- coef(gee)
  
  ext_cr3   <- extract_treat_contrasts_scaled(beta_std, V_cr3_std,   nm, sigma_E, sigma_C)
  ext_naive <- extract_treat_contrasts_scaled(beta_std, V_naive_std, nm, sigma_E, sigma_C)
  
  list(cr3 = ext_cr3, naive = ext_naive)
}

fit_gee_exch_cr3 <- function(df_long, form_fe_std, sigma_E, sigma_C) {
  
  gee <- tryCatch(
    geeglm(form_fe_std,
           id = df_long$cluster,
           data = df_long,
           family = gaussian(),
           corstr = "exchangeable"),
    error = function(e) NULL
  )
  if (is.null(gee)) return(NULL)
  
  nm <- names(coef(gee))
  
  V_cr3_std <- tryCatch(
    vcovCR(gee, cluster = df_long$cluster, type = "CR3"),
    error = function(e) NULL
    #error = function(e) tryCatch(vcovCL(gee, cluster = df_long$cluster),
    #                             error = function(e2) NULL)
  )
  V_cr3_std <- align_vcov_to_coef(V_cr3_std, nm)
  if (is.null(V_cr3_std)) return(NULL)
  
  V_naive_std <- get_vcov_naive_geeglm_raw(gee)
  V_naive_std <- align_vcov_to_coef(V_naive_std, nm)
  if (is.null(V_naive_std)) return(NULL)
  
  beta_std <- coef(gee)
  
  ext_cr3   <- extract_treat_contrasts_scaled(beta_std, V_cr3_std,   nm, sigma_E, sigma_C)
  ext_naive <- extract_treat_contrasts_scaled(beta_std, V_naive_std, nm, sigma_E, sigma_C)
  
  list(cr3 = ext_cr3, naive = ext_naive)
}

# -----------------------------------
# 6) INB composer
# -----------------------------------
to_inb <- function(ext, lambda, alpha = 0.05) {
  if (is.null(ext)) return(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
  inb <- lambda * ext$b_eff - ext$b_cost
  se  <- sqrt(pmax(lambda^2 * ext$var_eff + ext$var_cost - 2 * lambda * ext$cov_ce, 0))
  z   <- qnorm(1 - alpha/2)
  c(inb = inb, se = se, ci_l = inb - z * se, ci_u = inb + z * se)
}

# -----------------------------------
# 7) Single replicate
# -----------------------------------
eval_five_models_once <- function(dat, lambda = 1000, alpha = 0.05, sigma_E, sigma_C) {
  
  bd <- build_long_design(dat$long, sigma_E = sigma_E, sigma_C = sigma_C)
  
  g_ind  <- fit_gee_ind_cr3(bd$df, bd$form_fe_std, sigma_E, sigma_C)
  inb_gi_cr3   <- to_inb(g_ind$cr3,   lambda, alpha)
  inb_gi_naive <- to_inb(g_ind$naive, lambda, alpha)
  
  g_exc  <- fit_gee_exch_cr3(bd$df, bd$form_fe_std, sigma_E, sigma_C)
  inb_ge_cr3   <- to_inb(g_exc$cr3,   lambda, alpha)
  inb_ge_naive <- to_inb(g_exc$naive, lambda, alpha)
  
  rbind(
    data.frame(
      model = "GEE-IND",
      inb = inb_gi_cr3["inb"], se = inb_gi_cr3["se"],
      ci_l = inb_gi_cr3["ci_l"], ci_u = inb_gi_cr3["ci_u"],
      se_naive = inb_gi_naive["se"],
      ci_l_naive = inb_gi_naive["ci_l"],
      ci_u_naive = inb_gi_naive["ci_u"]
    ),
    data.frame(
      model = "GEE-EXCH",
      inb = inb_ge_cr3["inb"], se = inb_ge_cr3["se"],
      ci_l = inb_ge_cr3["ci_l"], ci_u = inb_ge_cr3["ci_u"],
      se_naive = inb_ge_naive["se"],
      ci_l_naive = inb_ge_naive["ci_l"],
      ci_u_naive = inb_ge_naive["ci_u"]
    )
  )
}

# -----------------------------------
# 8) Chunk simulation indexes
# -----------------------------------
all_ids <- seq_len(NSIM_TOT)
my_ids <- all_ids[((all_ids - 1) %% TASK_CNT + 1) == TASK_ID]

cat(sprintf("[INFO] Task %d handles %d replicates (%d..%d subset).\n",
            TASK_ID, length(my_ids), min(my_ids), max(my_ids)))

# -----------------------------------
# 9) Scenario
# -----------------------------------
datagen_args <- list(
  n = 16,           # I = 16 clusters
  m = 50,           # 50 individuals per cluster-period
  r = 0.025,        # sigma_C = 1/r = 40; lambda*r = 25
  
  rho0E = 0.05,     # within-period Effect ICC
  rho1E = 0.025,    # CAC*rho0E = 0.5*0.05
  
  rho0C = 0.05,     # within-period Cost ICC
  rho1C = 0.025,    # CAC*rho0C = 0.5*0.05
  
  rho0EC = 0.025,   # 0.5*rho0E
  rho1EC = 0.0125,  # CAC*rho0EC = 0.5*0.025
  rho2EC = 0.5,
  
  eff = c(
    0.5,             # alpha1
    20               # gamma1
  ),
  
  time.eff = c(
    # Effect period effects: 0.25 * 1 * (j-1)/8
    0.03125,
    0.06250,
    0.09375,
    0.12500,
    0.15625,
    0.18750,
    0.21875,
    0.25000,
    
    # Cost period effects: 0.25 * 40 * (j-1)/8
    1.2500,
    2.5000,
    3.7500,
    5.0000,
    6.2500,
    7.5000,
    8.7500,
    10.0000
  )                  # length = 16, so J = 16/2 + 1 = 9
)

# Use DGP marginal SDs for standardization (fixed across replicates)
sigma_E_fix <- 1
sigma_C_fix <- sigma_E_fix / datagen_args$r

inb_true <- LAMBDA * datagen_args$eff[1] - datagen_args$eff[2]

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
      iter = i, model = c("GEE-IND", "GEE-EXCH"),
      inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_,
      se_naive = NA_real_, ci_l_naive = NA_real_, ci_u_naive = NA_real_,
      ok = FALSE
    )
    next
  }
  
  tab <- eval_five_models_once(
    dgo, lambda = LAMBDA, alpha = ALPHA,
    sigma_E = sigma_E_fix, sigma_C = sigma_C_fix
  )
  
  tab$iter <- i
  tab$ok <- with(tab,
                 is.finite(inb) & is.finite(se) & is.finite(ci_l) & is.finite(ci_u) &
                   is.finite(se_naive) & is.finite(ci_l_naive) & is.finite(ci_u_naive)
  )
  results[[k]] <- tab[, c("iter","model","inb","se","se_naive","ci_l","ci_u","ci_l_naive","ci_u_naive","ok")]
  
  if (k %% max(1, length(my_ids) %/% 10) == 0) {
    cat(sprintf("[INFO] progress: %d/%d (iter=%d)\n", k, length(my_ids), i))
  }
}

res_df <- do.call(rbind, results)

# -----------------------------------
# 11) Save RDS (atomic)
# -----------------------------------
out_file <- file.path(OUT_DIR, sprintf("chunk_task%03d_of%03d.rds", TASK_ID, TASK_CNT))
tmp <- paste0(out_file, ".tmp")

saveRDS(list(
  meta = list(task_id = TASK_ID, task_cnt = TASK_CNT,
              nsim_total = NSIM_TOT, seed0 = SEED0, lambda = LAMBDA,
              alpha = ALPHA, inb_true = inb_true,
              datagen_args = datagen_args,
              sigma_E = sigma_E_fix, sigma_C = sigma_C_fix,
              note = "naive/model-based computed on standardized stacked outcome; transformed back to original scale"),
  results = res_df
), file = tmp)

file.rename(tmp, out_file)
cat("[INFO] Saved:", out_file, "\n")

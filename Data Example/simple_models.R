#!/usr/bin/env Rscript

# =========================================================
#  REAL DATA EXAMPLE — Stepped-Wedge CEA (Bivariate)
#  Methods:
#    1) Unscaled GEE (independence) + CR2 robust SE
#    2) Unscaled GEE (exchangeable) + CR2 robust SE
#    3) Two-Stage Bootstrap (TSB) no-shrink BCa
#    4) Two-Stage Bootstrap (TSB) no-shrink BCa, period-preserving Stage-2
#
#  Missingness handling (comments):
#    A) Outcome-level missingness (paired outcomes): DROP incomplete pairs
#       - ~1% pairs have missing cost/effect; remove them (pair-level complete case).
#    B) Structural missingness (cluster-period empty cells): KEEP as-is
#       - Do NOT impute empty cluster-period cells; models use observed rows only.
#
#  Key modeling choice:
#    - Adjust for SITE fixed effects (2 sites) and allow site effects to differ by outcome
#      via label:factor(site).
# =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(geepack)
  library(clubSandwich)
  library(sandwich)
})

options(contrasts = c("contr.treatment", "contr.poly"))

f <- "/gpfs/gibbs/project/li_fan/qs78/CEA-SWD-Project/Final_version/Data_Example/Haines_29088237/Standardized data/trial_data.csv"

LAMBDA <- 216
ALPHA  <- 0.05
R_BOOT_TSB <- 200
SEED0 <- 1

# Per instructor feedback: OK to drop incomplete outcome pairs (~1%)
DROP_INCOMPLETE_PAIRS <- TRUE

# =========================================================
# 1) Read data + map variables
# =========================================================
cat("[INFO] Reading:", f, "\n")
dt <- fread(f)

stopifnot(all(c("id_cluster","site","time","trt") %in% names(dt)))
stopifnot(all(c("out_cont_1","out_cont_3") %in% names(dt)))
#stopifnot(all(c("out_cont_2","out_cont_3") %in% names(dt)))

dt <- dt %>%
  mutate(
    cluster = as.integer(id_cluster),  # clustering unit
    site    = as.integer(site),        # higher-level center/site (2 sites)
    time    = as.integer(time),        # period index
    arm     = as.integer(trt),         # treatment indicator (0/1)
    effect  = as.numeric(out_cont_1),  # Effect outcome (e.g., acute_los)
    #effect  = as.numeric(out_cont_2),  # Effect outcome (e.g., log(acute_los))
    cost    = as.numeric(out_cont_3)   # Cost outcome (e.g., totalcost)
  )

cat("\n=== UNIQUES ===\n")
cat("clusters:", length(unique(dt$cluster)), "\n")
cat("sites:   ", length(unique(dt$site)), "\n")
cat("times:   ", length(unique(dt$time)), " range:", paste(range(dt$time), collapse=".."), "\n")
cat("arm lvls:", paste(sort(unique(dt$arm)), collapse=", "), "\n")

cat("\n=== CHECK: site vs cluster mapping ===\n")
cat("Sites per cluster (should be 1 always):\n")
print(summary(dt %>% distinct(cluster, site) %>% count(cluster) %>% pull(n)))
cat("Clusters per site (if >1, then site != cluster):\n")
print(summary(dt %>% distinct(site, cluster) %>% count(site) %>% pull(n)))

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
  stop("[ERROR] This script assumes DROP_INCOMPLETE_PAIRS=TRUE for valid pair-based TSB.")
}


# =========================================================
# 4) Build stacked long data for bivariate models (GEE/TSB)
#    Each original row -> two rows (effect, cost) with shared obsid=patid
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

# Safety: enforce pair completeness (required for pair-resampling in TSB)
stopifnot(all(table(long$obsid) == 2L))
stopifnot(all(is.finite(long$yL)))

# =========================================================
# 5) Mean model (fixed effects)
#    - Period fixed effects: factor(time)
#    - Outcome-specific period effects: label*time_f
#    - Outcome-specific treatment effects: arm*label
#    - Outcome-specific site fixed effects: label:factor(site)
# =========================================================
form_fe <- yL ~ label * time_f + arm * label + label:factor(site)

cat("\n=== DESIGN MATRIX RANK CHECK ===\n")
X <- model.matrix(form_fe, data = long)
cat("Rank:", qr(X)$rank, " / ", ncol(X), "\n")
if (qr(X)$rank < ncol(X)) {
  warning("Design matrix is rank-deficient (arm/time/site may be non-separable under incomplete design).")
}

# =========================================================
# 6) Treatment contrast extractor + INB function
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
# 7) GEE fits (CR2 robust inference)
#    We ALSO print geepack::summary() for debugging / diagnostics.
# =========================================================
fit_gee_ind_cr2 <- function(df_long, form_fe) {
  
  gee <- tryCatch(
    geeglm(form_fe, id = cluster, data = df_long,
           family = gaussian(), corstr = "independence"),
    error = function(e) NULL
  )
  if (is.null(gee)) return(NULL)
  
  cat("\n--- geepack::summary() (NOTE: SE here is NOT CR2) ---\n")
  print(summary(gee))
  
  V <- tryCatch(
    vcovCR(gee, cluster = df_long$cluster, type = "CR2"),
    error = function(e) tryCatch(vcovCL(gee, cluster = df_long$cluster),
                                 error = function(e2) NULL)
  )
  if (is.null(V)) return(NULL)
  
  # Print CR2 SE for key treatment coefficients, if present
  se_cr2 <- sqrt(diag(V))
  nm <- names(coef(gee))
  cat("\n--- CR2 SE (used for inference): key coefficients ---\n")
  key <- intersect(names(se_cr2), c("arm","arm:labelcost","arm:label.cost","labelcost:arm","label.cost:arm"))
  if (length(key)) print(se_cr2[key])
  
  beta <- coef(gee); nm <- names(beta)
  extract_treat_contrasts(beta, V, nm)
}

fit_gee_exch_cr2 <- function(df_long, form_fe) {
  
  gee <- tryCatch(
    geeglm(form_fe, id = cluster, data = df_long,
           family = gaussian(), corstr = "exchangeable"),
    error = function(e) NULL
  )
  if (is.null(gee)) return(NULL)
  
  cat("\n--- geepack::summary() (NOTE: SE here is NOT CR2) ---\n")
  print(summary(gee))
  
  V <- tryCatch(
    vcovCR(gee, cluster = df_long$cluster, type = "CR2"),
    error = function(e) tryCatch(vcovCL(gee, cluster = df_long$cluster),
                                 error = function(e2) NULL)
  )
  if (is.null(V)) return(NULL)
  
  se_cr2 <- sqrt(diag(V))
  cat("\n--- CR2 SE (used for inference): key coefficients ---\n")
  key <- intersect(names(se_cr2), c("arm","arm:labelcost","arm:label.cost","labelcost:arm","label.cost:arm"))
  if (length(key)) print(se_cr2[key])
  
  beta <- coef(gee); nm <- names(beta)
  extract_treat_contrasts(beta, V, nm)
}

# =========================================================
# 8) TSB (Two-Stage Bootstrap) — No-shrink BCa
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
# 9) Run: GEE + TSB
# =========================================================
set.seed(SEED0)

cat("\n=== FIT: GEE_ind_CR2 ===\n")
g_ind_ext <- fit_gee_ind_cr2(long, form_fe)
cat(sprintf("[GEE_ind_CR2] ΔLOS (treat on raw LOS) = %.6f\n", g_ind_ext$dE))
cat(sprintf("[GEE_ind_CR2] ΔC   (treat on cost)    = %.6f\n", g_ind_ext$dC))
cat(sprintf("[GEE_ind_CR2] ΔE   (health gain=-ΔLOS)= %.6f\n", -g_ind_ext$dE))
res_gi <- to_inb(g_ind_ext, LAMBDA, ALPHA)
print(res_gi)

cat("\n=== FIT: GEE_exch_CR2 ===\n")
g_exc_ext <- fit_gee_exch_cr2(long, form_fe)
cat(sprintf("[GEE_exch_CR2] ΔLOS (treat on raw LOS) = %.6f\n", g_exc_ext$dE))
cat(sprintf("[GEE_exch_CR2] ΔC   (treat on cost)    = %.6f\n", g_exc_ext$dC))
cat(sprintf("[GEE_exch_CR2] ΔE   (health gain=-ΔLOS)= %.6f\n", -g_exc_ext$dE))
res_ge <- to_inb(g_exc_ext, LAMBDA, ALPHA)
print(res_ge)

cat("\n=== FIT: TSB_no_shrink_BCa ===\n")
plug1 <- fit_fe_inb_tsb(long, LAMBDA)
cat(sprintf("[TSB_no_shrink_BCa] ΔLOS (treat on raw LOS) = %.6f\n", plug1$dLOS))
cat(sprintf("[TSB_no_shrink_BCa] ΔC   (treat on cost)    = %.6f\n", plug1$dC))
cat(sprintf("[TSB_no_shrink_BCa] ΔE   (health gain=-ΔLOS)= %.6f\n", plug1$dE))
tsb1 <- TSB_no_shrink_BCa(long, LAMBDA, R = R_BOOT_TSB, conf = 1 - ALPHA, seed = SEED0 + 111)
if (!isTRUE(tsb1$ok)) {
  print(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
} else {
  print(c(inb = tsb1$inb, se = tsb1$se, ci_l = tsb1$ci_bca[1], ci_u = tsb1$ci_bca[2]))
}

cat("\n=== FIT: TSB_no_shrink_BCa_period ===\n")
plug2 <- fit_fe_inb_tsb(long, LAMBDA)
cat(sprintf("[TSB_no_shrink_BCa_period] ΔLOS (treat on raw LOS) = %.6f\n", plug2$dLOS))
cat(sprintf("[TSB_no_shrink_BCa_period] ΔC   (treat on cost)    = %.6f\n", plug2$dC))
cat(sprintf("[TSB_no_shrink_BCa_period] ΔE   (health gain=-ΔLOS)= %.6f\n", plug2$dE))
tsb2 <- TSB_no_shrink_BCa_by_period(long, LAMBDA, R = R_BOOT_TSB, conf = 1 - ALPHA, seed = SEED0 + 222)
if (!isTRUE(tsb2$ok)) {
  print(c(inb = NA_real_, se = NA_real_, ci_l = NA_real_, ci_u = NA_real_))
} else {
  print(c(inb = tsb2$inb, se = tsb2$se, ci_l = tsb2$ci_bca[1], ci_u = tsb2$ci_bca[2]))
}

cat("\n=== SUMMARY TABLE ===\n")
out_tab <- rbind(
  data.frame(model = "GEE_ind_CR2",  t(res_gi)),
  data.frame(model = "GEE_exch_CR2", t(res_ge)),
  data.frame(model = "TSB_no_shrink_BCa",
             inb  = ifelse(isTRUE(tsb1$ok), tsb1$inb, NA_real_),
             se   = ifelse(isTRUE(tsb1$ok), tsb1$se,  NA_real_),
             ci_l = ifelse(isTRUE(tsb1$ok), tsb1$ci_bca[1], NA_real_),
             ci_u = ifelse(isTRUE(tsb1$ok), tsb1$ci_bca[2], NA_real_)),
  data.frame(model = "TSB_no_shrink_BCa_period",
             inb  = ifelse(isTRUE(tsb2$ok), tsb2$inb, NA_real_),
             se   = ifelse(isTRUE(tsb2$ok), tsb2$se,  NA_real_),
             ci_l = ifelse(isTRUE(tsb2$ok), tsb2$ci_bca[1], NA_real_),
             ci_u = ifelse(isTRUE(tsb2$ok), tsb2$ci_bca[2], NA_real_))
)
print(out_tab)

cat("\nDONE.\n")




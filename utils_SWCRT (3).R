############################################################################################################
#                                                                                                          #
#        program:        utils_SWCRT.R                                                                     #
#                                                                                                          #
#        usage:          to propose LOD and MMD in stepped-wedge CRTs for cost-effectiveness              #
#                                                                                                          #
#        assumption:     nested exchangeable correlation structure                                         #
#                        equal cluster size across time periods                                            #
#                        cross-sectional design (different individuals in each cluster-period)             #
#                                                                                                          #
#        required:       base R, nloptr package for optimization                                           #
#                                                                                                          #
#        parameters:                                                                                       #
#          rho0_E:       within-period effect ICC                                                          #
#          rho0_C:       within-period cost ICC                                                            #
#          rho1_E:       between-period effect ICC                                                         #
#          rho1_C:       between-period cost ICC                                                           #
#          rho0_EC:      within-period effect-cost ICC                                                     #
#          rho1_EC:      between-period effect-cost ICC                                                    #
#          rho2_EC:      within-individual effect-cost ICC                                                 #
#          J:            number of time periods                                                            #
#          L:            number of steps (crossover points)                                                #
#                                                                                                          #
############################################################################################################

# ============================================================================================================
# helper functions
# ============================================================================================================

# compute design constants for stepped-wedge design
compute_design_constants_SWCRT <- function(I, J, L) {
  # h represents number of clusters per step
  h <- I / L
  
  # for J >= L + 1
  if (J < L + 1) {
    stop("Number of periods J must be >= L + 1")
  }
  
  # U = sum_i sum_j Z_ij
  U <- (L * (L + 1) * h) / 2 + L * h * (J - L - 1)
  
  # V = sum_i (sum_j Z_ij)^2
  V <- (1/3 * L^3 + 1/2 * L^2 + 1/6 * L) * h + 
    L * h * (J - L - 1)^2 + 
    (J - L - 1) * L * (L + 1) * h
  
  # W = sum_j (sum_i Z_ij)^2
  W <- (1/3 * L^3 + 1/2 * L^2 + 1/6 * L) * h^2 + 
    L^2 * h^2 * (J - L - 1)
  
  return(list(U = U, V = V, W = W))
}

# compute variance of INMB estimator for stepped-wedge design
compute_variance_SWCRT <- function(I, K, rho0_E, rho1_E, rho0_C, rho1_C, 
                                   rho0_EC, rho1_EC, rho2_EC, J, L, lambda, sigma_E, sigma_C) {
  # check natural constraints on ICCs
  # (i) rho0_E >= rho1_E
  if (rho0_E < rho1_E) return(NA_real_)
  
  # (ii) rho0_C >= rho1_C
  if (rho0_C < rho1_C) return(NA_real_)
  
  # (iii) rho0_EC <= min(rho0_E, rho0_C)
  if (rho0_EC > rho0_E || rho0_EC > rho0_C) return(NA_real_)
  
  # (iv) rho1_EC <= min(rho1_E, rho1_C)
  if (rho1_EC > rho1_E || rho1_EC > rho1_C) return(NA_real_)
  
  # (v) rho0_EC >= rho1_EC
  if (rho0_EC < rho1_EC) return(NA_real_)
  
  # check validity constraints for correlation structure
  if (1 - rho0_E <= 0) return(NA_real_)
  if (1 - rho0_C <= 0) return(NA_real_)
  
  # compute kappa values
  kappa_E <- 1 + (K - 1) * rho0_E - K * rho1_E
  kappa_C <- 1 + (K - 1) * rho0_C - K * rho1_C
  kappa_EC <- rho2_EC + (K - 1) * rho0_EC - K * rho1_EC
  
  # check kappa > 0
  if (kappa_E <= 0) return(NA_real_)
  if (kappa_C <= 0) return(NA_real_)
  
  # check additional validity constraints
  if (1 + (K - 1) * rho0_E + K * (J - 1) * rho1_E <= 0) return(NA_real_)
  if (1 + (K - 1) * rho0_C + K * (J - 1) * rho1_C <= 0) return(NA_real_)
  
  # get design constants
  design_const <- compute_design_constants_SWCRT(I, J, L)
  U <- design_const$U
  V <- design_const$V
  W <- design_const$W
  
  # compute intermediate terms
  Delta <- (1 / K^2) * sigma_E^2 * sigma_C^2 * (kappa_E * kappa_C - kappa_EC^2)
  
  if (Delta <= 0) return(NA_real_)
  
  Delta_star <- Delta + J * sigma_E^2 * sigma_C^2 * 
    ((1 / K) * (kappa_E * rho1_C + kappa_C * rho1_E - 2 * kappa_EC * rho1_EC) + 
       J * (rho1_E * rho1_C - rho1_EC^2))
  
  if (Delta_star <= 0) return(NA_real_)
  
  varphi <- J * (I * U - W) / Delta + 
    (U^2 - I * V) * (1 / Delta - 1 / Delta_star)
  
  eta <- varphi * J * (I * U - W) + 
    J^2 * (1 / Delta_star) * (U^2 - I * V) * sigma_E^2 * sigma_C^2 * 
    (rho1_E * rho1_C - rho1_EC^2) * 
    (varphi + (1 / Delta_star) * (U^2 - I * V))
  
  if (eta <= 0) return(NA_real_)
  
  # compute variance
  term1 <- (varphi / K) * (lambda^2 * kappa_E * sigma_E / sigma_C - 
                             2 * lambda * kappa_EC + 
                             kappa_C * sigma_C / sigma_E)
  
  term2 <- (J / Delta_star) * (U^2 - I * V) * 
    (lambda^2 * rho1_E * sigma_E / sigma_C - 
       2 * lambda * rho1_EC + 
       rho1_C * sigma_C / sigma_E)
  
  var_beta <- (I * J * sigma_E * sigma_C / eta) * (term1 - term2)
  
  # check if variance is positive
  if (var_beta <= 0) return(NA_real_)
  
  return(var_beta)
}
############################################################################################################






##### Example #####
I <- 30   # clusters
J <- 4    # periods
L <- 3    # steps (J >= L+1；I/L must be integer)
K <-30   # individuals per cluster-period
lambda  <- 1000
sigma_E <- 1
sigma_C <- 40

# ====== simple exchangeable ======
rho0_E  <- 0.01
rho0_C  <- 0.01
rho0_EC <- 0.005

# simple exchangeable: rho1 = rho0
rho1_E  <- rho0_E
rho1_C  <- rho0_C
rho1_EC <- rho0_EC

# within-individual cost-effect correlation
rho2_EC <- 0.5

var_simple <- compute_variance_SWCRT(
  I = I, K = K,
  rho0_E = rho0_E, rho1_E = rho1_E,
  rho0_C = rho0_C, rho1_C = rho1_C,
  rho0_EC = rho0_EC, rho1_EC = rho1_EC,
  rho2_EC = rho2_EC,
  J = J, L = L,
  lambda = lambda, sigma_E = sigma_E, sigma_C = sigma_C
)

var_simple
se_simple <- sqrt(var_simple)
se_simple








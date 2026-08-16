# MTH210 Project - Statistical Computing
# Name: Vaibhav Khare
# Roll No. 251080109
# Course : M.Sc (statistics)

# -------------------------------
# 1. Input Data
# -------------------------------
obs <- c(1.025, 0.659, 0.442, 2.164, 1.190, 2.578, 1.158, 2.588,
         0.763, 1.873, 1.355, 0.863, 1.496, 1.408, 0.385, 1.741,
         1.029, 2.635, 2.236, 3.003, 1.114, 1.504, 2.105, 1.025, 1.194)

N <- length(obs)

# -------------------------------
# 2. Estimation via Profile Likelihood (NR for lambda)
# -------------------------------
estimate_params <- function(sample_data, max_steps = 120, tolerance = 1e-3) {
  
  n <- length(sample_data)
  
  # Initial values
  lam <- log(2) / median(sample_data)
  alp <- -n / sum(log(1 - exp(-lam * sample_data)))
  
  change <- Inf
  step <- 0
  
  while(change > tolerance && step < max_steps) {
    
    e_term <- exp(-lam * sample_data)
    d_term <- 1 - e_term
    
    S1 <- sum((sample_data * e_term) / d_term)
    S2 <- sum((sample_data^2 * e_term) / (d_term^2))
    
    # Score and derivative
    score <- (n / lam) - sum(sample_data) + (alp - 1) * S1
    slope <- -(n / lam^2) - (alp - 1) * S2
    
    if(is.na(slope) || slope == 0) break
    
    lam_new <- lam - score / slope
    
    if(lam_new <= 0) lam_new <- 1e-5
    
    alp_new <- -n / sum(log(1 - exp(-lam_new * sample_data)))
    
    change <- abs(lam_new - lam) + abs(alp_new - alp)
    
    lam <- lam_new
    alp <- alp_new
    
    step <- step + 1
  }
  
  return(list(alpha = alp, lambda = lam, iter = step))
}

# Run estimation
fit <- estimate_params(obs)

cat("MLE Estimates:\n")
print(fit)

alpha_est <- fit$alpha
lambda_est <- fit$lambda

# -------------------------------
# 3. Bootstrap Procedure
# -------------------------------
B <- 500
set.seed(2026)

boot_param <- matrix(NA, nrow = B, ncol = 2)
boot_nonparam <- matrix(NA, nrow = B, ncol = 2)

# Parametric bootstrap
for(b in 1:B) {
  
  u <- runif(N)
  sim_data <- -(1 / lambda_est) * log(1 - u^(1 / alpha_est))
  
  est <- estimate_params(sim_data)
  
  boot_param[b, ] <- c(est$alpha, est$lambda)
}

# Non-parametric bootstrap
for(b in 1:B) {
  
  resample_data <- sample(obs, size = N, replace = TRUE)
  
  est <- estimate_params(resample_data)
  
  boot_nonparam[b, ] <- c(est$alpha, est$lambda)
}

# -------------------------------
# 4. Confidence Intervals
# -------------------------------
ci_param <- apply(boot_param, 2, quantile, probs = c(0.025, 0.975))
ci_nonparam <- apply(boot_nonparam, 2, quantile, probs = c(0.025, 0.975))

final_table <- data.frame(
  Estimate = c(alpha_est, lambda_est),
  Param_Lower = ci_param[1, ],
  Param_Upper = ci_param[2, ],
  NonParam_Lower = ci_nonparam[1, ],
  NonParam_Upper = ci_nonparam[2, ]
)

rownames(final_table) <- c("alpha", "lambda")

cat("\nConfidence Interval Summary:\n")
print(round(final_table, 4))
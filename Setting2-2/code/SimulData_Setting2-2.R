rm(list=ls())

library(mvtnorm)
library(survival)

# Setting2-2 : data with a DIFFERENT COVARIATE DISTRIBUTION in the EXTERNAL population (stand-alone: internal, external and validation data are all generated here).
#
# Design (500 replications; the data of replication r are generated with set.seed(1000 + 10 * (r - 1)))
#   Covariates X1, X2 ~ N(0, Sigma_x), Sigma_x = [1 0.15; 0.15 1]  (internal and validation populations)
#   Z | X ~ N(0.3 X1 + 0.3 X2, 1)                                  (linear, same in all populations)
#   T | X, Z ~ Weibull (rho = sqrt(2), shape 0.5), log HR = 0.5 X1 - 0.5 X2 + 0.5 Z; baseline-hazard shift nu = 0 (internal, validation) / 0.5 (external)
#   C | X ~ Exp(rate = 0.09577 exp(0.5 X1 - 0.5 X2)), administrative censoring at 1.2   (internal censoring ~ 28%)
#   Sample sizes: internal 100, external 5000, validation 2000 (internal population, for the prediction performance)
# Shifted EXTERNAL population (n = 5000, its own seed 100000 + 10 (r - 1)):
#   X1 ~ Gamma(shape 4, rate 1) - 4   (centred, sd 2, skewness 1, lower bound -4), independent of X2 ~ t_5 (centred, sd 1.29, heavy tails);
#   Z | X, T | X, Z and C | X are the SAME functions of X as above, so that the X-only external Cox model is still valid.
#   Both covariates are centred at zero so that nu (the baseline shift at X = 0) keeps its meaning.
#
# Implementation note: the internal and validation data come from the same random-number stream as the data with an UNSHIFTED external population
# (X ~ N(0, Sigma_x) in the external row), in which the validation data are generated AFTER the external data. The unshifted external data are therefore generated first
# (they use up random numbers) and then replaced by the shifted external data; this keeps the internal and validation data of the study.
# Rows of dat_cube: 1 = Internal, 2 = External, 3 = Validation; columns: X1, X2, Z, T, C, time, delta.
#
# Run from the repository root:  Rscript Setting2-2/code/SimulData_Setting2-2.R     (all 500 replications, ~3 min)
#                                Rscript Setting2-2/code/SimulData_Setting2-2.R 5   (test: the first 5 replications, saved as data/SimulData_Setting2-2_test5.RData)
# Output: Setting2-2/data/SimulData_Setting2-2.RData
Root = Sys.getenv("SIMUL_ROOT", "./")   # repository root (with the trailing slash)
Setting = "Setting2-2"
args = commandArgs(trailingOnly = TRUE)
n_test = if (length(args) >= 1) as.numeric(args[1]) else NA

##### Hyperparameters #####
seed = 1000
shift_seed = 100000
n_rep = if (is.na(n_test)) 500 else n_test
tstar = c(0.3, 0.7)
n_sample_vec = c(100, 5000, 2000)     # internal, external, validation
L = length(n_sample_vec)
n_ext = n_sample_vec[2]

weibull_rho = sqrt(2)                 # scale parameter of the Weibull
weibull_nu = 0.5                      # shape parameter of the Weibull
true_basehaz_nu = c(0, 0.5, 0)        # baseline hazard shift (internal = reference; external population: hazard exp(0.5) times the internal one; validation: internal population)
names(true_basehaz_nu) = c("Internal", "External", "Validation")

# Covariates (internal / validation): X ~ N(0, Sigma_x), centred at zero
p_x = 2
rho_x = 0.15
var_x = 1
Sigma_x = var_x * rho_x^abs(outer(1:p_x, 1:p_x, "-"))

# Outcome model (theta): log HR = X1, X2, Z; the reduced model (beta) is the Cox model with X1, X2 only (misspecified)
true_theta = c(0.5, -0.5, 0.5); p_theta = length(true_theta)
names(true_theta) = c("X1", "X2", "Z")
# Z | X (linear): (1, X1, X2)
true_gamma = c(0, 0.3, 0.3); p_gamma = length(true_gamma)
true_sig2 = 1.0
# Censoring C | X ~ Exp(rate = cens_rate0 * exp(alpha1 X1 + alpha2 X2)) plus administrative censoring at 1.2
true_alpha = c(0.5, -0.5)
cens_rate0 = 0.09577
admin_time = 1.2

# Shifted external population
gen_external = function(n) {
  X = cbind(rgamma(n, shape = 4, rate = 1) - 4, rt(n, df = 5))
  Z = cbind(rep(0, n), X) %*% true_gamma + rnorm(n, mean = 0, sd = sqrt(true_sig2))
  u = runif(n)
  adj_lambda = exp(cbind(X, Z) %*% true_theta) * weibull_rho * exp(true_basehaz_nu["External"])
  tt = (-log(u) / adj_lambda)^weibull_nu
  cc = rexp(n, rate = cens_rate0 * exp(X %*% true_alpha))
  cbind(X, Z, tt, cc, pmin(tt, cc, admin_time), as.numeric(tt <= pmin(cc, admin_time)))
}

# Cox / linear-model summaries of the data of row j of dat_cube (stored for the analyses and the summaries)
fit_summaries = function(S, j) {
  n = n_sample_vec[j]
  tmp = as.data.frame(S$dat_cube[j, 1:n, ])
  design = S$dat_cube[j, 1:n, 1:3]
  cox_full = coxph(Surv(time, delta) ~ X1 + X2 + Z, data = tmp)
  S$theta_mat[j, ] = summary(cox_full)$coefficients[, 1]
  S$theta_var_mat[j, ] = summary(cox_full)$coefficients[, 3]^2
  S$V_theta_cube[j, , ] = vcov(cox_full)
  cox_reduced = coxph(Surv(time, delta) ~ X1 + X2, data = tmp)
  S$beta_mat[j, ] = summary(cox_reduced)$coefficients[, 1]
  S$beta_var_mat[j, ] = summary(cox_reduced)$coefficients[, 3]^2
  # risk scores (linear predictors), in the order of dat_cube: true (X,Z)'theta, (X,Z)'theta_hat (full Cox fit), X'beta_hat (reduced Cox fit)
  S$risk_cube[j, 1:n, 1] = design %*% true_theta
  S$risk_cube[j, 1:n, 2] = design %*% S$theta_mat[j, ]
  S$risk_cube[j, 1:n, 3] = S$dat_cube[j, 1:n, 1:p_x] %*% S$beta_mat[j, ]
  Z_lm = lm(Z ~ X1 + X2, data = tmp)
  S$gamma_mat[j, ] = summary(Z_lm)$coefficients[, 1]
  S$gamma_var_mat[j, ] = summary(Z_lm)$coefficients[, 2]^2
  S$sig2_vec[j] = summary(Z_lm)$sigma^2
  S$cens_rate_vec[j] = 1 - mean(tmp$delta)
  S
}

##### Generate data #####
SimulData = vector("list", n_rep)
cov_summ = NULL; orig_cens = orig_beta = NULL
for (i_rep in 1:n_rep) {
  set.seed(seed + 10 * (i_rep - 1))

  S = list(true_theta = true_theta, true_gamma = true_gamma, true_sig2 = true_sig2, true_alpha = true_alpha,
           weibull_rho = weibull_rho, weibull_nu = weibull_nu, true_basehaz_nu = true_basehaz_nu,
           dat_cube = array(0, dim = c(L, max(n_sample_vec), 7), dimnames = list(c("Internal", "External", "Validation"), NULL, c("X1", "X2", "Z", "T", "C", "time", "delta"))),
           theta_mat = matrix(NA, L, p_theta), theta_var_mat = matrix(NA, L, p_theta), V_theta_cube = array(0, dim = c(L, p_theta, p_theta)),
           gamma_mat = matrix(NA, L, p_gamma), gamma_var_mat = matrix(NA, L, p_gamma), sig2_vec = rep(NA_real_, L), tstar = tstar,
           beta_mat = matrix(NA, L, p_x), beta_var_mat = matrix(NA, L, p_x),
           risk_cube = array(0, dim = c(L, max(n_sample_vec), 3), dimnames = list(c("Internal", "External", "Validation"), NULL, c("true_theta", "theta_hat", "beta_hat"))),
           cens_rate_vec = rep(NA_real_, L))

  # internal, (unshifted) external, validation: X, Z | X, T | X, Z, C | X, in this order
  for (j in 1:L) {
    n = n_sample_vec[j]
    S$dat_cube[j, 1:n, 1:p_x] = rmvnorm(n, mean = rep(0, p_x), sigma = Sigma_x)
    S$dat_cube[j, 1:n, 3] = cbind(rep(0, n), S$dat_cube[j, 1:n, 1:p_x]) %*% true_gamma + rnorm(n, mean = 0, sd = sqrt(true_sig2))
    u = runif(n)
    design = S$dat_cube[j, 1:n, 1:3]
    adj_lambda = exp(design %*% true_theta) * weibull_rho * exp(true_basehaz_nu[j])
    tt = S$dat_cube[j, 1:n, 4] = (-log(u) / adj_lambda)^weibull_nu
    cc = S$dat_cube[j, 1:n, 5] = rexp(n, rate = cens_rate0 * exp(S$dat_cube[j, 1:n, 1:2] %*% true_alpha))
    S$dat_cube[j, 1:n, 6] = pmin(tt, cc, admin_time)
    S$dat_cube[j, 1:n, 7] = (tt <= pmin(cc, admin_time))
    S = fit_summaries(S, j)
  }
  orig_cens = c(orig_cens, S$cens_rate_vec[2]); orig_beta = cbind(orig_beta, S$beta_mat[2, ])

  # replace the external data by the shifted external population (own seed)
  set.seed(shift_seed + 10 * (i_rep - 1))
  dc = gen_external(n_ext)
  colnames(dc) = dimnames(S$dat_cube)[[3]]
  S$dat_cube[2, 1:n_ext, ] = dc
  S = fit_summaries(S, 2)
  S$ext_covariate_shift = "X1 ~ Gamma(4,1) - 4, X2 ~ t5, independent"
  SimulData[[i_rep]] = S

  # diagnostics: share of the internal subjects outside the central 99.8% range of the external covariate
  tmp = as.data.frame(S$dat_cube[2, 1:n_ext, ]); Xi = S$dat_cube[1, 1:100, 1:2]
  cov_summ = rbind(cov_summ, c(sd1 = sd(tmp$X1), skew1 = mean(((tmp$X1 - mean(tmp$X1)) / sd(tmp$X1))^3), sd2 = sd(tmp$X2),
                               out = mean(Xi[, 1] < quantile(tmp$X1, 0.001) | Xi[, 1] > quantile(tmp$X1, 0.999) | Xi[, 2] < quantile(tmp$X2, 0.001) | Xi[, 2] > quantile(tmp$X2, 0.999))))
  if (i_rep %% 50 == 0) print(paste0("Replication ", i_rep, " done"))
}

cat("\nExternal censoring rate (mean over replications): unshifted", round(mean(orig_cens), 3), " shifted", round(mean(sapply(SimulData, function(s) s$cens_rate_vec[2])), 3),
    "  | internal:", round(mean(sapply(SimulData, function(s) s$cens_rate_vec[1])), 3), "\n")
cat("External X1 sd / skewness, X2 sd (mean over replications):", round(colMeans(cov_summ)[1:3], 2), "\n")
cat("Share of internal subjects outside the central 99.8% range of the external X:", round(colMeans(cov_summ)[4], 4), "\n")
cat("Reduced Cox model fitted to the external data (beta_mat[2, ], mean over replications):\n  unshifted:", round(rowMeans(orig_beta), 3), "\n  shifted  :", round(rowMeans(sapply(SimulData, function(s) s$beta_mat[2, ])), 3), "\n")

dir.create(paste0(Root, Setting, "/data"), showWarnings = FALSE, recursive = TRUE)
out_file = paste0(Root, Setting, "/data/SimulData_", Setting, if (!is.na(n_test)) paste0("_test", n_test) else "", ".RData")
rm(args, orig_cens, orig_beta, cov_summ, Root, Setting, S, tmp, dc, design, Xi, u, tt, cc, adj_lambda, n, j, i_rep)   # (paths are not stored in the data file)
save(list = setdiff(ls(), "out_file"), file = out_file)
cat("saved:", out_file, "\n")

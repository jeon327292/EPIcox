rm(list=ls())

library(mvtnorm)
library(survival)
library(muhaz)

seed = 1000

# Setting2-1 : IDENTICAL to the final Setting2-1 (same seed, X, Z1, Z2, u, gamma, alpha, baseline shift 0.5, n = 100/5000/2000, 500 reps) EXCEPT that the true outcome model has NO Z2:X5 interaction (theta = X1-X6, Z1, Z2 : p = 8, same values)
# Censoring C depends on X1, X2 only (Setting2-2 is the same data with independent censoring; same seed, so X, Z1, Z2 and T are identical).
# Validation data (n_val = 2000, internal population) are for the evaluation of the prediction performance; they are generated after the internal and external data, so the first two are unchanged.
#   The theta/gamma/beta fits of the validation row are fitted to the validation data itself (population reference only, not for prediction).
# 500 replications. Run from the repository root; the data are saved to Setting2-1/data/SimulData_Setting2-1.RData

##### Functions
J=5000


# Hyperparameters
weibull_rho = sqrt(2) # scale parameter of Weibull
weibull_nu = 0.5           # shape parameter of Weibull
true_basehaz_nu = c(0, 0.5, 0)   # baseline hazard shift: the external population has hazard exp(0.5) times the internal one (internal = reference, 0); the validation data come from the internal population (0)
names(true_basehaz_nu) = c("Internal", "External", "Validation")


# Covariates: X1-X6 ~ N(0, Sigma_x), Sigma_x[i,j] = rho_x^|i-j|, centered at zero
p_x = 6
rho_x = 0.15
Sigma_x = rho_x^abs(outer(1:p_x, 1:p_x, "-"))


# True values
# Outcome model (theta): log HR = X1..X6, Z1, Z2 (Z2 is centered, +-0.5)
# The reduced model (beta) is the Cox model with X1..X6 only (misspecified)
true_theta = c(0.25, -0.25, 0.2, -0.2, 0.15, -0.15, 0.6, -0.6); p_theta = length(true_theta)
names(true_theta) = c(paste0("X",1:p_x), "Z1", "Z2")

# Z2 | X (logistic, no intercept => P(Z2=1)=0.5, Z2 is coded as Z2-0.5 so that it is centered at zero): (1, X1, X3)
true_gamma2 = c(0, 0.5, -0.5); p_gamma2 = length(true_gamma2)

# Z1 | X, Z2 (linear): (1, X1, X2, X3, X4, Z2)
# Z1 and Z2 have large effects on the outcome (0.6, -0.6) and Z1 depends on X1-X4, so that the X-only Cox model (beta) differs from the full model (theta)
true_gamma1 = c(0, 0.3, 0.3, 0.3, 0.3, 0.4); p_gamma1 = length(true_gamma1)
true_sig2 = 1.0

# Censoring C | X1, X2 ~ Exp(rate = cens_rate0 * exp(alpha1*X1 + alpha2*X2)) (depends on X1 and X2 only, not on Z1), plus administrative censoring at 1.2
# cens_rate0 is calibrated so that the overall censoring rate of the internal population is 25% (the external population, with the hazard shift, has ~16%)
true_alpha = c(0.5, -0.5)
cens_rate0 = 0.0942   # recalibrated for the model without the interaction (0.09315 with it) so that the internal censoring rate is again 25%
admin_time = 1.2


### Generate data
n_rep = 500;

SimulData = NULL
for(i_rep in 1:n_rep){
  #i_rep=1;
  set.seed(seed)

  tstar = c(0.3, 0.7);     # external time points

  n_sample_vec = c(100, 5000, 2000)     # internal, external, validation
  L = length(n_sample_vec)

  dat_cube = array(0, dim=c(L, max(n_sample_vec), 12))
  dimnames(dat_cube)[[3]] = c(paste0("X",1:p_x),"Z1","Z2","T","C","time","delta")
  dimnames(dat_cube)[[1]] = c("Internal", "External", "Validation")

  theta_mat = matrix(NA, nrow=L, ncol=p_theta)
  theta_var_mat = matrix(NA, nrow=L, ncol=p_theta)
  V_theta_cube = array(0, dim=c(L, p_theta, p_theta))
  gamma1_mat = matrix(NA, nrow=L, ncol=p_gamma1)
  gamma1_var_mat = matrix(NA, nrow=L, ncol=p_gamma1)
  sig2_vec = c()
  gamma2_mat = matrix(NA, nrow=L, ncol=p_gamma2)
  gamma2_var_mat = matrix(NA, nrow=L, ncol=p_gamma2)
  beta_mat = matrix(NA, nrow=L, ncol=p_x)
  beta_var_mat = matrix(NA, nrow=L, ncol=p_x)
  # risk scores (linear predictors) : [sample, subject, score] with score = true (X,Z)'theta, (X,Z)'theta_hat (full Cox fit), X'beta_hat (reduced Cox fit)
  risk_cube = array(0, dim=c(L, max(n_sample_vec), 3))
  dimnames(risk_cube) = list(c("Internal", "External", "Validation"), NULL, c("true_theta", "theta_hat", "beta_hat"))
  cens_rate_vec = c()

  for(j in 1:L){
    #j=1
    n_sample = n_sample_vec[j]

    # X, Z2 | X, Z1 | X, Z2
    dat_cube[j,1:n_sample,1:p_x] = rmvnorm(n_sample, mean=rep(0,p_x), sigma=Sigma_x)
    dat_cube[j,1:n_sample,8] = rbinom(n_sample, 1, plogis(cbind(rep(1,n_sample), dat_cube[j,1:n_sample,c(1,3)]) %*% true_gamma2)) - 0.5
    dat_cube[j,1:n_sample,7] = cbind(rep(0,n_sample), dat_cube[j,1:n_sample,c(1:4,8)]) %*% true_gamma1 + rnorm(n_sample, mean=0, sd=sqrt(true_sig2))

    # T & C & delta
    u = runif(n_sample)
    design = dat_cube[j,1:n_sample,1:8]
    adj_lambda = exp(design %*% true_theta)*weibull_rho * exp(true_basehaz_nu[j])
    tt = dat_cube[j,1:n_sample,9] = (-log(u)/(adj_lambda))^weibull_nu
    cc = dat_cube[j,1:n_sample,10] = rexp(n_sample, rate=cens_rate0*exp(dat_cube[j,1:n_sample,c(1,2)] %*% true_alpha))
    dat_cube[j,1:n_sample,11] = pmin(tt,cc,admin_time)
    dat_cube[j,1:n_sample,12] = (tt <= pmin(cc, admin_time))
    cens_rate_vec[j] = 1 - mean(dat_cube[j,1:n_sample,12])

    tmp = as.data.frame(dat_cube[j,1:n_sample,])

    cox_full = coxph(Surv(time, delta) ~ X1 + X2 + X3 + X4 + X5 + X6 + Z1 + Z2, data = tmp)
    theta_mat[j,] = summary(cox_full)$coefficients[,1]
    theta_var_mat[j,] = summary(cox_full)$coefficients[,3]^2
    V_theta_cube[j,,] = vcov(cox_full)

    cox_reduced = coxph(Surv(time, delta) ~ X1 + X2 + X3 + X4 + X5 + X6, data = tmp)
    beta_mat[j,] = summary(cox_reduced)$coefficients[,1]
    beta_var_mat[j,] = summary(cox_reduced)$coefficients[,3]^2

    # risk scores (linear predictors) of the n_sample subjects, in the order of dat_cube
    risk_cube[j,1:n_sample,1] = design %*% true_theta
    risk_cube[j,1:n_sample,2] = design %*% theta_mat[j,]
    risk_cube[j,1:n_sample,3] = dat_cube[j,1:n_sample,1:p_x] %*% beta_mat[j,]

    Z1_lm = lm(Z1 ~ X1 + X2 + X3 + X4 + Z2, data = tmp)
    gamma1_mat[j,] = summary(Z1_lm)$coefficients[,1]
    gamma1_var_mat[j,] = summary(Z1_lm)$coefficients[,2]^2
    sig2_vec[j] = summary(Z1_lm)$sigma^2

    Z2_glm = glm(I(Z2 > 0) ~ X1 + X3, family=binomial, data = tmp)
    gamma2_mat[j,] = summary(Z2_glm)$coefficients[,1]
    gamma2_var_mat[j,] = summary(Z2_glm)$coefficients[,2]^2
  }

  SimulData[[i_rep]] = list(true_theta = true_theta, true_gamma1 = true_gamma1, true_sig2 = true_sig2, true_gamma2 = true_gamma2, true_alpha = true_alpha,
                            weibull_rho = weibull_rho, weibull_nu = weibull_nu, true_basehaz_nu = true_basehaz_nu,
                            dat_cube = dat_cube, theta_mat = theta_mat, theta_var_mat = theta_var_mat, V_theta_cube = V_theta_cube,
                            gamma1_mat = gamma1_mat, gamma1_var_mat = gamma1_var_mat, sig2_vec = sig2_vec,
                            gamma2_mat = gamma2_mat, gamma2_var_mat = gamma2_var_mat, tstar = tstar,
                            beta_mat = beta_mat, beta_var_mat = beta_var_mat, risk_cube = risk_cube, cens_rate_vec = cens_rate_vec)

  seed = seed+10

}

Root = Sys.getenv("SIMUL_ROOT", "./")   # repository root (with the trailing slash)
dir.create(paste0(Root, "Setting2-1/data"), showWarnings = FALSE, recursive = TRUE)
rm(Root)
save.image(file = paste0(Sys.getenv("SIMUL_ROOT", "./"), "Setting2-1/data/SimulData_Setting2-1.RData"))

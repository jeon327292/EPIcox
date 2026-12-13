rm(list=ls())

library(mvtnorm)
library(survival)

seed = 1000

# Setting1 : the data-generating mechanism of "External1" of the submitted version (simul/Submitted version/SimulData_Weibull_0802.R), i.e. Scenario 1 of the original
# manuscript (error-free external information, homogeneous population), regenerated in the layout of the final Settings 2-1 to 2-3 with 500 replications.
#   X1, X2 ~ Uniform(-0.5, 0.5), independent ; Z | X ~ N(0.5 X1 + 0.5 X2, 0.1) (the variance is 0.1) ; Weibull proportional hazards with log HR = 0.5 X1 - 0.5 X2 + 0.5 Z (no interaction) ;
#   censoring C ~ Exp(rate = 0.3) (independent of everything, mean 1/0.3) plus administrative censoring at 1.2 ; no baseline hazard shift (internal = external = validation).
# NOTE : the original manuscript text says "exponential with mean 0.3"; the code (which is followed here) uses rate = 0.3 (mean 3.33). The overall censoring rate is ~29% (not 25%).
# Differences from the submitted-version file : n_rep = 500 (was 300) ; the internal sample has n = 100 (the submitted file stored n = 1000 and the analyses used its first 100 subjects) ; a validation sample (n = 2000,
#   same population) is added for the prediction performance (generated after the internal and external data) ; the Cox / Z-model fits of the validation row are fitted to the validation data itself (population reference only).
# External sample n = 10000 (as External1 of the submitted version) ; it is used only for the estimated external information and for the target of the reduced Cox model.
# The reduced model (beta) is the Cox model with X1, X2 only (misspecified). Run from the repository root; the data are saved to Setting1/data/SimulData_Setting1.RData

##### Functions
J=5000


# Hyperparameters
weibull_rho = sqrt(2) # scale parameter of Weibull
weibull_nu = 0.5           # shape parameter of Weibull
true_basehaz_nu = c(0, 0, 0)   # same baseline hazard for internal, external and validation data
names(true_basehaz_nu) = c("Internal", "External", "Validation")


# Covariates: X1, X2 ~ U(-0.5, 0.5), independent
p_x = 2


# True values
# Outcome model (theta): log HR = X1, X2, Z (no interaction)
true_theta = c(0.5, -0.5, 0.5); p_theta = length(true_theta)
names(true_theta) = c(paste0("X",1:p_x), "Z")

# Z | X (linear): (1, X1, X2), Var = sig2
true_gamma = c(0, 0.5, 0.5); p_gamma = length(true_gamma)
true_sig2 = 0.1

# Censoring C ~ Exp(rate = cens_rate), independent of X and Z, plus administrative censoring at 1.2
cens_rate = 0.3
admin_time = 1.2


### Generate data
n_rep = 500;

SimulData = NULL
for(i_rep in 1:n_rep){
  #i_rep=1;
  set.seed(seed)

  tstar = c(0.3, 0.7);     # external time points

  n_sample_vec = c(100, 10000, 2000)     # internal, external, validation
  L = length(n_sample_vec)

  dat_cube = array(0, dim=c(L, max(n_sample_vec), 7))
  dimnames(dat_cube)[[3]] = c(paste0("X",1:p_x),"Z","T","C","time","delta")
  dimnames(dat_cube)[[1]] = c("Internal", "External", "Validation")

  theta_mat = matrix(NA, nrow=L, ncol=p_theta)
  theta_var_mat = matrix(NA, nrow=L, ncol=p_theta)
  V_theta_cube = array(0, dim=c(L, p_theta, p_theta))
  gamma_mat = matrix(NA, nrow=L, ncol=p_gamma)
  gamma_var_mat = matrix(NA, nrow=L, ncol=p_gamma)
  sig2_vec = c()
  beta_mat = matrix(NA, nrow=L, ncol=p_x)
  beta_var_mat = matrix(NA, nrow=L, ncol=p_x)
  # risk scores (linear predictors) : [sample, subject, score] with score = true (X,Z)'theta, (X,Z)'theta_hat (full Cox fit), X'beta_hat (reduced Cox fit)
  risk_cube = array(0, dim=c(L, max(n_sample_vec), 3))
  dimnames(risk_cube) = list(c("Internal", "External", "Validation"), NULL, c("true_theta", "theta_hat", "beta_hat"))
  cens_rate_vec = c()

  for(j in 1:L){
    #j=1
    n_sample = n_sample_vec[j]

    # X, Z | X
    dat_cube[j,1:n_sample,1] = runif(n_sample, -0.5, 0.5)
    dat_cube[j,1:n_sample,2] = runif(n_sample, -0.5, 0.5)
    dat_cube[j,1:n_sample,3] = cbind(rep(0,n_sample), dat_cube[j,1:n_sample,1:p_x]) %*% true_gamma + rnorm(n_sample, mean=0, sd=sqrt(true_sig2))

    # T & C & delta
    u = runif(n_sample)
    design = dat_cube[j,1:n_sample,1:3]
    adj_lambda = exp(design %*% true_theta)*weibull_rho * exp(true_basehaz_nu[j])
    tt = dat_cube[j,1:n_sample,4] = (-log(u)/(adj_lambda))^weibull_nu
    cc = dat_cube[j,1:n_sample,5] = rexp(n_sample, rate=cens_rate)
    dat_cube[j,1:n_sample,6] = pmin(tt,cc,admin_time)
    dat_cube[j,1:n_sample,7] = (tt <= pmin(cc, admin_time))
    cens_rate_vec[j] = 1 - mean(dat_cube[j,1:n_sample,7])

    tmp = as.data.frame(dat_cube[j,1:n_sample,])

    cox_full = coxph(Surv(time, delta) ~ X1 + X2 + Z, data = tmp)
    theta_mat[j,] = summary(cox_full)$coefficients[,1]
    theta_var_mat[j,] = summary(cox_full)$coefficients[,3]^2
    V_theta_cube[j,,] = vcov(cox_full)

    cox_reduced = coxph(Surv(time, delta) ~ X1 + X2, data = tmp)
    beta_mat[j,] = summary(cox_reduced)$coefficients[,1]
    beta_var_mat[j,] = summary(cox_reduced)$coefficients[,3]^2

    # risk scores (linear predictors) of the n_sample subjects, in the order of dat_cube
    risk_cube[j,1:n_sample,1] = design %*% true_theta
    risk_cube[j,1:n_sample,2] = design %*% theta_mat[j,]
    risk_cube[j,1:n_sample,3] = dat_cube[j,1:n_sample,1:p_x] %*% beta_mat[j,]

    Z_lm = lm(Z ~ X1 + X2, data = tmp)
    gamma_mat[j,] = summary(Z_lm)$coefficients[,1]
    gamma_var_mat[j,] = summary(Z_lm)$coefficients[,2]^2
    sig2_vec[j] = summary(Z_lm)$sigma^2
  }

  SimulData[[i_rep]] = list(true_theta = true_theta, true_gamma = true_gamma, true_sig2 = true_sig2,
                            cens_rate = cens_rate, weibull_rho = weibull_rho, weibull_nu = weibull_nu, true_basehaz_nu = true_basehaz_nu,
                            dat_cube = dat_cube, theta_mat = theta_mat, theta_var_mat = theta_var_mat, V_theta_cube = V_theta_cube,
                            gamma_mat = gamma_mat, gamma_var_mat = gamma_var_mat, sig2_vec = sig2_vec, tstar = tstar,
                            beta_mat = beta_mat, beta_var_mat = beta_var_mat, risk_cube = risk_cube, cens_rate_vec = cens_rate_vec)

  seed = seed+10

}

Root = Sys.getenv("SIMUL_ROOT", "./")   # repository root (with the trailing slash)
dir.create(paste0(Root, "Setting1/data"), showWarnings = FALSE, recursive = TRUE)
rm(Root)
save.image(file = paste0(Sys.getenv("SIMUL_ROOT", "./"), "Setting1/data/SimulData_Setting1.RData"))

rm(list=ls())

# [Setting2-2] Analysis of the data with a shifted EXTERNAL covariate distribution (X1 ~ centered Gamma(4,1), X2 ~ t5 ; see SimulData_Setting2-2.R).

# EPI (the full extension of the proposed method : external information ESTIMATED from external data, nu ESTIMATED) for Setting2-2 : the Z | X model is an OVER-SPECIFIED working model and its coefficients are shrunk by the Bayesian adaptive LASSO.
# Outcome model log HR = X1, X2, Z (p = 3). Z working model : Z | X, x3, x4 ~ N( W gamma, sig2 ), W = (1, X1, X2, X1*X2 - c12, X1^2 - c11, X2^2 - c22, x3, x4) (8 terms), where
#   x3 ~ N(0, 0.5^2) and x4 ~ Bernoulli(0.4) are noise covariates that are generated here (they are not in the data), and the quadratic terms are centered by their internal-sample
#   means c (for the stability of the intercept ; it does not change the model). The true Z | X1, X2 is linear : true gamma = (0, 0.3, 0.3, 0, 0, 0, 0, 0).
# Adaptive LASSO : gamma_j | zeta2_j ~ N(0, zeta2_j), zeta2_j | alpha_j ~ Exp(rate = alpha_j/2), alpha_j ~ Gamma(1, 1) (Gibbs updates of zeta2 and alpha).
# The MCMC chain is written in Rcpp (EPIcox/src/EPI_chain.cpp, package EPIcox).
# Run : set rep_no below (or "Rscript Setting2-2_EPI.R <rep_no>") ; one replication per run.
# Results : Setting2-2/EPI_cox500/Rep#.RData (raw draws) and plots/
Setting = "Setting2-2"
Root = Sys.getenv("SIMUL_ROOT", "./")   # on another machine : export SIMUL_ROOT=/path/to/simul/  (with the trailing slash)
Folder_data = paste0(Root, Setting, "/data/")
data_file = paste0(Folder_data, "SimulData_", Setting, ".RData")                     # the 500 replications (made by SimulData_Setting2-2.R)
if (!file.exists(data_file)) data_file = paste0(Folder_data, "SimulData_", Setting, "_subset.RData")   # otherwise the stored subset (replication 1 only)
load(data_file)

ext_type = "est"      # EPI : external information estimated from the external data (Cox model fitted to n_EXT external subjects)
n_EXT = 500           # external sample size
nu_mode = "est"       # EPI : the baseline-hazard shift nu is ESTIMATED (started at 0)
num_boot = 50         # number of bootstrap samples of the external data (ext_type = "est")
plot_REP = c(1:10)    # replications for which the trace plots are made
rep_no = 1            # replication to run (1-500) ; or "Rscript <this script> <rep_no>"
args = commandArgs(trailingOnly = TRUE)
if (length(args) == 1) rep_no = as.numeric(args[1])
REP = rep_no
n_rep = length(REP)

Folder = paste0(Root, Setting, "/EPI_cox", n_EXT, "/")
dir.create(paste0(Folder, "plots"), showWarnings = FALSE, recursive = TRUE)

library(mvtnorm); library(survival); library(statmod)
library(EPIcox)                         # the MCMC chain (epi_chain) and the summary functions ; install it first (see the top-level README)

##### Settings of the chain #####
n_iter = 5000; burnin = 2000
n_gh = 30; gh = gauss.quad.prob(n_gh, dist = "normal")        # Gauss-Hermite nodes for the integral over Z | X
true_gamma_exact = true_gamma                                  # the correct Z model (1, X1, X2), used for the true external information
true_gamma = c(true_gamma_exact, 0, 0, 0, 0, 0)                # truth in the 8-term working model (1, X1, X2, X1*X2, X1^2, X2^2, x3, x4)
names(true_gamma) = c("(Intercept)", "X1", "X2", "X1*X2", "X1^2", "X2^2", "x3", "x4")
p_gamma = length(true_gamma)
step_theta = c(0.4, 0.4, 0.4); step_gamma = c(0.2, 0.25, 0.25, 0.25, 0.15, 0.15, 0.5, 0.4); step_sig2 = 0.3; step_nu = 0.18; kappa = 20
alpha_prior = 1/2; c_betavar = 0.125                           # Beta prior of the discrete hazards lambda_j

##### Functions #####
# true interval-wise probabilities ( P(T<=t1*|X), P(t1*<T<=t2*|X), P(T>t2*|X) ) : true Weibull baseline, true outcome model and true Z model, external baseline hazard shift
surv_prob_true = function(X, theta, gamma, sig2, rho, nu, basehaz_nu, time) {
  n = nrow(X); mu_z = as.vector( cbind(1, X) %*% gamma ); lp_x = as.vector( X %*% theta[1:2] ) + basehaz_nu
  expo = exp( lp_x + theta[3] * (mu_z + outer(rep(1,n), sqrt(sig2)*gh$nodes)) )
  surv = sapply(time, function(tt) as.vector( exp(expo * (-rho * tt^(1/nu))) %*% gh$weights ))
  pr = cbind( 1-surv[,1], surv[,1]-surv[,2], surv[,2] ); colnames(pr) = c("p1", "p2", "p3"); return(pr)
}
# interval-wise probabilities from an (external) Cox model fitted on X1, X2 only : S(t|X) = exp( -H0(t) exp(X'beta) ), H0 = Breslow estimate
surv_prob_cox = function(coxfit, X, time) {
  bh = basehaz(coxfit, centered = FALSE)
  H0 = sapply(time, function(tt) { idx = which(bh$time <= tt); if (length(idx) == 0) 0 else bh$hazard[max(idx)] })
  lp = as.vector( X %*% coef(coxfit)[colnames(X)] )
  surv = exp( -outer(exp(lp), H0) )
  pr = cbind( 1-surv[,1], surv[,1]-surv[,2], surv[,2] ); colnames(pr) = c("p1", "p2", "p3"); return(pr)
}
# Dirichlet parameters matching the point estimate, the variances and the covariance of the bootstrap
Dir_objective_ftn <- function(alpha, p_hat, p_hat_var, p_hat_cov) {
  alpha_0 <- sum(alpha); alpha_tilde <- alpha/alpha_0
  eq1 <- p_hat[1] - alpha_tilde[1]; eq2 <- p_hat[2] - alpha_tilde[2]
  eq4 <- p_hat_var[1] - (alpha_tilde[1]*(1-alpha_tilde[1]))/(alpha_0 + 1)
  eq5 <- p_hat_var[2] - (alpha_tilde[2]*(1-alpha_tilde[2]))/(alpha_0 + 1)
  eq10 <- p_hat_var[1] + p_hat_var[2] + 2*p_hat_cov[1,2] - (alpha_tilde[3]*(1-alpha_tilde[3]))/(alpha_0 + 1)
  return(sum(c(eq1, eq2, eq4, eq5, eq10)^2))
}


########## Repetition ##########
for(i_rep in 1:n_rep){

  # skip the repetitions that are already done (the raw draws are saved at the end of each repetition)
  if (file.exists(paste0(Folder, "Rep", REP[i_rep], ".RData"))) { print(paste0("Repetition ", REP[i_rep], " is already done: skipped")); next }
  rep_strt_time = proc.time()[3]
  set.seed(REP[i_rep]*100)

  n_IPD = 100
  dat_IPD = as.data.frame(SimulData[[REP[i_rep]]]$dat_cube[1,1:n_IPD,c("time", "X1", "X2", "Z", "delta")])
  sort_idx = order(dat_IPD[,"time"])   # position of the sorted subjects in the original order (columns of SimulData risk_cube / dat_cube)
  dat_IPD = dat_IPD[ sort_idx, ]       # DATA should be sorted as the order of time
  fail_num = sum(dat_IPD$delta)
  X2_IPD = as.matrix(dat_IPD[,c("X1","X2")])
  X_IPD = as.matrix(dat_IPD[,c("X1","X2","Z")]); delta_IPD = dat_IPD$delta          # theta model : X1, X2, Z
  x3 = rnorm(n_IPD, mean = 0, sd = 0.5); x4 = rbinom(n_IPD, size = 1, prob = 0.4)  # noise covariates of the working model (independent of everything else, so the time-sorted order does not matter)
  center_const = c(mean(dat_IPD$X1*dat_IPD$X2), mean(dat_IPD$X1^2), mean(dat_IPD$X2^2))   # centering constants of the quadratic terms (internal sample)
  W_Z = cbind(1, dat_IPD$X1, dat_IPD$X2, dat_IPD$X1*dat_IPD$X2 - center_const[1], dat_IPD$X1^2 - center_const[2], dat_IPD$X2^2 - center_const[3], x3, x4)
  colnames(W_Z) = names(true_gamma)
  time_indx = sapply(tstar, function(tt) max(which(dat_IPD$time <= tt)) + 1)       # index of log_baseline_surv for S0(tk*) = prod_{t_j <= tk*} (1 - lambda_j)

  ### Initial values (estimated from the internal data)
  coxfit = coxph(Surv(time, delta) ~ X1 + X2 + Z, data=dat_IPD); theta_cox = summary(coxfit)$coefficient[,1]
  Z_lm = lm(dat_IPD$Z ~ W_Z - 1)       # OLS of the working Z model (W_Z has the intercept column)
  lambda_init = rep(0, n_IPD); lambda_init[which(delta_IPD==1)] = 1/fail_num

  ### External information
  ext_nu = true_basehaz_nu["External"]
  prob_true_interval = surv_prob_true(X = X2_IPD, theta = true_theta, gamma = true_gamma_exact, sig2 = true_sig2, rho = weibull_rho, nu = weibull_nu, basehaz_nu = ext_nu, time = tstar)
  prob_ext_interval = NULL; prob_ext_var = NULL; theta_cox_ext = NULL; dir_param_IPD = matrix(1, n_IPD, 3)
  if (ext_type == "est") {
    dat_EXT = as.data.frame(SimulData[[REP[i_rep]]]$dat_cube[2,1:n_EXT,c("time", "X1", "X2", "Z", "delta")])
    coxfit_ext = coxph(Surv(time, delta) ~ X1 + X2, data=dat_EXT); theta_cox_ext = summary(coxfit_ext)$coefficient[,1]
    prob_ext_interval = surv_prob_cox(coxfit = coxfit_ext, X = X2_IPD, time = tstar)
    prob_IPD_boot = array( 0, dim = c(num_boot, n_IPD, length(tstar)+1) )
    for ( bb in 1:num_boot ) {
      dat_EXT_boot = dat_EXT[sample(1:n_EXT, n_EXT, replace = T),]
      prob_IPD_boot[bb,,] = surv_prob_cox(coxfit = coxph(Surv(time, delta) ~ X1 + X2, data = dat_EXT_boot), X = X2_IPD, time = tstar)
    }
    prob_ext_var = apply(prob_IPD_boot, 2:3, var)
    for(i in 1:n_IPD) {
      optim_result <- optim(par = c(1,1,1), fn = Dir_objective_ftn, p_hat = prob_ext_interval[i,], p_hat_var = prob_ext_var[i,], p_hat_cov = var(prob_IPD_boot[,i,]),
                            method = "L-BFGS-B", lower = c(1e-10, 1e-10, 1e-10), control=list(factr=1e7, maxit=1000))
      dir_param_IPD[i,] = optim_result$par
    }
  }
  prob_ad_init = if (ext_type == "est") as.matrix(prob_ext_interval) else as.matrix(prob_true_interval); colnames(prob_ad_init) = NULL

  ### Run the chain (Rcpp)
  dat = list(X_out = X_IPD, delta = as.integer(delta_IPD), px = 2L, has_z2 = FALSE, x5col = 0L,
             W1a = W_Z, W1b = W_Z, W1obs = W_Z, Z1 = dat_IPD$Z, gh_nodes = gh$nodes, gh_weights = gh$weights, time_idx = as.integer(time_indx),
             dir_param = dir_param_IPD, beta_a = c_betavar*alpha_prior, beta_b = c_betavar*(1-alpha_prior), sd_flat = 100)
  init = list(theta = as.numeric(theta_cox), lambda = lambda_init, gamma1 = as.numeric(coef(Z_lm)), sig2 = summary(Z_lm)$sigma^2,
              nu = if (nu_mode == "known") as.numeric(ext_nu) else 0, prob_ad = prob_ad_init, zeta2 = rep(1, p_gamma), alpha = rep(1, p_gamma))
  tune = list(step_theta = step_theta, step_gamma1 = step_gamma, step_lambda = seq(from = 0.02, to = 0.15, length.out = n_IPD),
              step_sig2 = step_sig2, step_nu = step_nu, kappa = kappa, alpha_shape = 1, alpha_rate = 1)
  opt = list(n_iter = n_iter, print_every = 1000, lasso = TRUE, update_nu = (nu_mode == "est"), update_ad = (ext_type == "est"))
  print(paste0("Repetition ", REP[i_rep], " : setup done in ", round((proc.time()[3] - rep_strt_time)/60, 2), " min, running the chain"))
  fit = epi_chain(dat, init, tune, opt)

  theta_draw = fit$theta_draw; lambda_draw = fit$lambda_draw; gamma_draw = fit$gamma1_draw
  sig2_draw = fit$sig2_draw; nu_draw = fit$nu_draw; post_summary = fit$post_summary; colnames(post_summary) = c("loglkh", "-KL")
  prob_ad_draw = if (ext_type == "est") fit$prob_ad_draw else array(0, dim = c(n_iter, n_IPD, length(tstar)+1))
  zeta2_draw = fit$zeta2_draw; alpha_draw = fit$alpha_draw
  acc_theta = fit$acc_theta; acc_lambda = fit$acc_lambda; acc_gamma = fit$acc_gamma1; acc_sig2 = fit$acc_sig2; acc_nu = fit$acc_nu; acc_ad = fit$acc_ad

  # trace plots
  if (REP[i_rep] %in% plot_REP) {
    png(file=paste0(Folder, "plots/Rep", REP[i_rep], "_theta.png"), width=1000, height=1200, pointsize=25)
    par(mfrow=c(length(true_theta),1), mai=c(0.8,0.8,0.6,0.6), mgp = c(1.5, 0.5, 0))
    for(j in 1:length(true_theta)) { plot(theta_draw[,j], type="l", ylab=paste0("theta", j, " (", names(true_theta)[j], ")")); abline(h=mean(theta_draw[(burnin+1):n_iter,j]), col="gold", lwd=3); abline(h=true_theta[j], col="red", lwd=3); abline(v=burnin, col="blue", lwd=3); abline(h=theta_cox[j], col="green", lwd=3) }
    dev.off()
    png(file=paste0(Folder, "plots/Rep", REP[i_rep], "_gamma_sig2_nu.png"), width=1000, height=1600, pointsize=25)
    par(mfrow=c(p_gamma+2,1), mai=c(0.8,0.8,0.6,0.6), mgp = c(1.5, 0.5, 0))
    for(gg in 1:p_gamma) { plot(gamma_draw[,gg], type="l", ylab=paste0("gamma_", gg)); abline(h=mean(gamma_draw[(burnin+1):n_iter,gg]), col="gold", lwd=3); abline(h=true_gamma[gg], col="red", lwd=3); abline(v=burnin, col="blue", lwd=3); abline(h=coef(Z_lm)[gg], col="green", lwd=3) }
    plot(sig2_draw, type="l", ylab="sig2"); abline(h=mean(sig2_draw[(burnin+1):n_iter]), col="gold", lwd=3); abline(h=true_sig2, col="red", lwd=3); abline(v=burnin, col="blue", lwd=3)
    plot(nu_draw, type="l", ylab="nu"); abline(h=mean(nu_draw[(burnin+1):n_iter]), col="gold", lwd=3); abline(h=ext_nu, col="red", lwd=3); abline(v=burnin, col="blue", lwd=3)
    dev.off()
  }

  # risk scores (linear predictors) (X,Z)'theta of the internal subjects : posterior mean and sd over the MC samples after burn-in (same order as dat_IPD)
  risk_draw = X_IPD %*% t(theta_draw[(burnin+1):n_iter,])
  risk_post_mean = rowMeans(risk_draw); risk_post_sd = apply(risk_draw, 1, sd)
  rm(risk_draw)

  rep_time_min <- (proc.time()[3] - rep_strt_time)/60
  print( paste0(REP[i_rep], "th repetiton ",  round(rep_time_min,2), " min") )

  save_obj = c("true_theta", "true_gamma", "true_sig2", "weibull_rho", "weibull_nu", "true_basehaz_nu", "theta_draw", "lambda_draw", "gamma_draw", "sig2_draw", "nu_draw",
               "prob_ad_draw", "post_summary", "prob_true_interval", "theta_cox", "rep_time_min", "sort_idx", "risk_post_mean", "risk_post_sd",
               "acc_theta", "acc_lambda", "acc_gamma", "acc_sig2", "acc_nu", "acc_ad", "n_iter", "burnin", "ext_type", "n_EXT", "nu_mode",
               "zeta2_draw", "alpha_draw", "x3", "x4", "center_const", "true_gamma_exact")
  if (ext_type == "est") save_obj = c(save_obj, "prob_ext_interval", "prob_ext_var", "dir_param_IPD", "theta_cox_ext")
  save( list = save_obj, file = paste0(Folder, "Rep", REP[i_rep], ".RData") )

} # for(i_rep in 1:n_rep)

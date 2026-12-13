rm(list=ls())

# EPI (the full extension of the proposed method : external information ESTIMATED from external data, nu ESTIMATED) for Setting2-1 : the Z1 | X, Z2 model is an OVER-SPECIFIED working model and its coefficients are shrunk by the Bayesian adaptive LASSO
# (the Z2 | X model stays the correct logistic model). Outcome model : theta = X1-X6, Z1, Z2 (p = 8, no interaction).
# Z1 working model : Z1 | X, Z2 ~ N( W gamma1, sig2 ), W = (1, X1-X6, Z2, X1^2-c1, ..., X6^2-c6) (14 terms), c_k = the mean of X_k^2 in the internal sample (the squares are centered
#   for the stability of the intercept ; it does not change the model). True gamma1 = (0, 0.3, 0.3, 0.3, 0.3, 0, 0, 0.4, 0, 0, 0, 0, 0, 0) : X5, X6 and the six squares are the noise terms.
# Adaptive LASSO : gamma1_j | zeta2_j ~ N(0, zeta2_j), zeta2_j | alpha_j ~ Exp(rate = alpha_j/2), alpha_j ~ Gamma(1, 1) (Gibbs updates of zeta2 and alpha).
# The MCMC chain is written in Rcpp (EPIcox/src/EPI_chain.cpp, package EPIcox).
# Run : set rep_no below (or "Rscript Setting2-1_EPI.R <rep_no>") ; one replication per run.
# Results : Setting2-1/EPI_<multinom500 | rsf5000>/Rep#.RData (raw draws) and plots/
Setting = "Setting2-1"
Root = Sys.getenv("SIMUL_ROOT", "./")   # on another machine : export SIMUL_ROOT=/path/to/simul/  (with the trailing slash)
Folder_data = paste0(Root, Setting, "/data/")
data_file = paste0(Folder_data, "SimulData_", Setting, ".RData")                     # the 500 replications (made by SimulData_Setting2-1.R)
if (!file.exists(data_file)) data_file = paste0(Folder_data, "SimulData_", Setting, "_subset.RData")   # otherwise the stored subset (replication 1 only)
load(data_file)

ext_type = "est"      # EPI : external information estimated from external data : "est" = multinomial logit (n_EXT = 500) ; "rsf" = random survival forest (n_EXT = 5000, run Setting2-1_ExtInfo_RSF.R first)
n_EXT = if (ext_type == "rsf") 5000 else 500   # external sample size
nu_mode = "est"       # EPI : the baseline-hazard shift nu is ESTIMATED (started at 0)
num_boot = 30         # number of bootstrap samples of the external data (ext_type = "est")
plot_REP = c(1:10)    # replications for which the trace plots are made
rep_no = 1            # replication to run (1-500) ; or "Rscript <this script> <rep_no>"
args = commandArgs(trailingOnly = TRUE)
if (length(args) == 1) rep_no = as.numeric(args[1])
REP = rep_no
n_rep = length(REP)

Folder = paste0(Root, Setting, "/EPI_", if (ext_type == "rsf") "rsf5000" else paste0("multinom", n_EXT), "/")
dir.create(paste0(Folder, "plots"), showWarnings = FALSE, recursive = TRUE)

library(mvtnorm); library(survival); library(statmod); library(nnet)
library(EPIcox)                         # the MCMC chain (epi_chain) and the summary functions ; install it first (see the top-level README)

##### Settings of the chain #####
n_iter = 5000; burnin = 2000
n_gh = 30; gh = gauss.quad.prob(n_gh, dist = "normal")        # Gauss-Hermite nodes for the integral over Z1 | X, Z2
true_gamma1_exact = true_gamma1                                    # the correct Z1 model (1, X1-X4, Z2), used for the true external information
true_gamma1 = c(true_gamma1_exact[1:5], 0, 0, true_gamma1_exact[6], rep(0, 6))   # truth in the 14-term working model (1, X1-X6, Z2, six squares)
names(true_gamma1) = c("(Intercept)", paste0("X",1:6), "Z2", paste0("X",1:6,"^2"))
p_gamma1 = length(true_gamma1); p_gamma2 = length(true_gamma2)   # Z1 working model : 14 terms ; Z2 | X1, X3 : (1, X1, X3)
step_theta = c(rep(0.4, 6), 0.5, 0.8); step_gamma1 = c(rep(0.2, 7), 0.4, rep(0.15, 6)); step_gamma2 = c(0.5, 0.6, 0.6)
step_sig2 = 0.3; step_nu = 0.18; kappa = 20
alpha_prior = 1/2; c_betavar = 0.125                             # Beta prior of the discrete hazards lambda_j

##### Functions #####
# design of the Z1 working model for a given value of Z2 : (1, X1-X6, Z2, X1^2-c1, ..., X6^2-c6), c = center_const (internal-sample means of the squares)
make_W1 = function(X6, z2) cbind(1, X6, z2, sweep(X6^2, 2, center_const))

# true interval-wise probabilities ( P(T<=t1*|X), P(t1*<T<=t2*|X), P(T>t2*|X) ) : true Weibull baseline, true outcome model and true Z models, external baseline hazard shift
surv_prob_true = function(X, theta, gamma1, gamma2, sig2, rho, nu, basehaz_nu, time) {
  n = nrow(X); p_z2 = as.vector( plogis(cbind(1, X[,c(1,3)]) %*% gamma2) )
  mu_z1 = as.vector( cbind(1, X[,1:4]) %*% gamma1[1:5] ); lp_x = as.vector( X %*% theta[1:6] ) + basehaz_nu
  surv = matrix(0, nrow = n, ncol = length(time))
  for (z2 in c(-0.5, 0.5)) {
    w_z2 = if (z2 > 0) p_z2 else 1 - p_z2
    z1 = (mu_z1 + gamma1[6]*z2) + outer(rep(1,n), sqrt(sig2)*gh$nodes)
    expo = exp( (lp_x + theta[8]*z2) + theta[7]*z1 )
    for (k in 1:length(time)) surv[,k] = surv[,k] + w_z2 * as.vector( exp(expo * (-rho * time[k]^(1/nu))) %*% gh$weights )
  }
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
  dat_IPD = as.data.frame(SimulData[[REP[i_rep]]]$dat_cube[1,1:n_IPD,c("time", paste0("X",1:6), "Z1", "Z2", "delta")])
  dat_IPD = dat_IPD[, c("time", paste0("X",1:6), "Z1", "Z2", "delta")]
  sort_idx = order(dat_IPD[,"time"])   # position of the sorted subjects in the original order (columns of SimulData risk_cube / dat_cube)
  dat_IPD = dat_IPD[ sort_idx, ]       # DATA should be sorted as the order of time
  fail_num = sum(dat_IPD$delta)
  X6_IPD = as.matrix(dat_IPD[,paste0("X",1:6)])
  X_IPD = as.matrix(dat_IPD[,c(paste0("X",1:6), "Z1", "Z2")]); delta_IPD = dat_IPD$delta   # theta model : X1-X6, Z1, Z2
  Z2bin_IPD = as.numeric(dat_IPD$Z2 > 0); W_Z2 = cbind(1, dat_IPD$X1, dat_IPD$X3)                  # Z2 | X1, X3
  time_indx = sapply(tstar, function(tt) max(which(dat_IPD$time <= tt)) + 1)    # index of log_baseline_surv for S0(tk*) = prod_{t_j <= tk*} (1 - lambda_j)

  ### Initial values (estimated from the internal data)
  coxfit = coxph(Surv(time, delta) ~ X1 + X2 + X3 + X4 + X5 + X6 + Z1 + Z2, data=dat_IPD); theta_cox = summary(coxfit)$coefficient[,1]
  center_const = colMeans(X6_IPD^2)                                    # centering constants of the squares (internal sample)
  Z1_lm = lm(Z1 ~ X1 + X2 + X3 + X4 + X5 + X6 + Z2, data = dat_IPD)    # initial values : the 8 non-square terms by least squares, the squares at 0
  Z2_glm = glm(I(Z2 > 0) ~ X1 + X3, family = binomial, data = dat_IPD)
  lambda_init = rep(0, n_IPD); lambda_init[which(delta_IPD==1)] = 1/fail_num

  ### External information
  ext_nu = true_basehaz_nu["External"]
  prob_true_interval = surv_prob_true(X = X6_IPD, theta = true_theta, gamma1 = true_gamma1_exact, gamma2 = true_gamma2, sig2 = true_sig2,
                                      rho = weibull_rho, nu = weibull_nu, basehaz_nu = ext_nu, time = tstar)
  nom_prob_hat = NULL; dir_param_IPD = matrix(1, n_IPD, 3)
  if (ext_type == "est") {
    dat_EXT = as.data.frame(SimulData[[REP[i_rep]]]$dat_cube[2,1:n_EXT,c(paste0("X",1:6),"T")])
    dat_EXT$V = as.factor( ifelse(dat_EXT$T<tstar[1],1, ifelse(tstar[1]<=dat_EXT$T & dat_EXT$T<tstar[2],2, ifelse(dat_EXT$T>=tstar[2],3,0))) )
    dtest_IPD = dat_IPD[,paste0("X",1:6)]
    nom_model0 = nnet::multinom(V ~ X1 + X2 + X3 + X4 + X5 + X6, data = dat_EXT, trace = FALSE)
    nom_prob_hat = predict(nom_model0, newdata = dtest_IPD, type = "prob"); colnames(nom_prob_hat) = c("p1", "p2", "p3")
    prob_IPD_boot = array( 0, dim = c(num_boot, n_IPD, length(tstar)+1) )
    for ( bb in 1:num_boot ) {
      dat_EXT_boot = dat_EXT[sample(1:n_EXT, n_EXT, replace = T),]
      prob_IPD_boot[bb,,] = predict(nnet::multinom(V ~ X1 + X2 + X3 + X4 + X5 + X6, data = dat_EXT_boot, trace = FALSE), newdata = dtest_IPD, type = "prob")
    }
    nom_prob_var_hat = apply(prob_IPD_boot,2:3,var)
    for(i in 1:n_IPD) {
      optim_result <- optim(par = c(1,1,1), fn = Dir_objective_ftn, p_hat = nom_prob_hat[i,], p_hat_var = nom_prob_var_hat[i,], p_hat_cov = var(prob_IPD_boot[,i,]),
                            method = "L-BFGS-B", lower = c(1e-10, 1e-10, 1e-10), control=list(factr=1e7, maxit=1000))
      dir_param_IPD[i,] = optim_result$par
    }
  }
  if (ext_type == "rsf") {
    # external information from the random survival forest fitted to the (censored) external data, n_EXT = 5000 : computed once per replication by Setting2-1_ExtInfo_RSF.R (run it first)
    # (stored in the original order of the internal subjects -> reorder by survival time ; nom_prob_hat = point estimate of the external information, as for the multinomial model)
    ext_file = paste0(Root, Setting, "/ExtInfo_RSF/Rep", REP[i_rep], ".RData")
    if (!file.exists(ext_file)) stop(paste0("External information not found : run Setting2-1_ExtInfo_RSF.R first (", ext_file, ")"))
    ext_env = new.env(); load(ext_file, envir = ext_env)
    nom_prob_hat = ext_env$prob_ext_interval[sort_idx,]; dir_param_IPD = ext_env$dir_param_IPD[sort_idx,]
  }
  prob_ad_init = if (ext_type != "true") as.matrix(nom_prob_hat) else as.matrix(prob_true_interval); colnames(prob_ad_init) = NULL

  ### Run the chain (Rcpp)
  dat = list(X_out = X_IPD, delta = as.integer(delta_IPD), px = 6L, has_z2 = TRUE, x5col = -1L,
             W1a = make_W1(X6_IPD, -0.5), W1b = make_W1(X6_IPD, 0.5), W1obs = make_W1(X6_IPD, dat_IPD$Z2), Z1 = dat_IPD$Z1,
             W2 = W_Z2, Z2bin = as.integer(Z2bin_IPD), gh_nodes = gh$nodes, gh_weights = gh$weights, time_idx = as.integer(time_indx),
             dir_param = dir_param_IPD, beta_a = c_betavar*alpha_prior, beta_b = c_betavar*(1-alpha_prior), sd_flat = 100)
  init = list(theta = as.numeric(theta_cox), lambda = lambda_init, gamma1 = c(as.numeric(coef(Z1_lm)), rep(0, 6)), gamma2 = as.numeric(coef(Z2_glm)), sig2 = summary(Z1_lm)$sigma^2,
              nu = if (nu_mode == "known") as.numeric(ext_nu) else 0, prob_ad = prob_ad_init, zeta2 = rep(1, p_gamma1), alpha = rep(1, p_gamma1))
  tune = list(step_theta = step_theta, step_gamma1 = step_gamma1, step_gamma2 = step_gamma2, step_lambda = seq(from = 0.02, to = 0.15, length.out = n_IPD),
              step_sig2 = step_sig2, step_nu = step_nu, kappa = kappa, alpha_shape = 1, alpha_rate = 1)
  opt = list(n_iter = n_iter, print_every = 1000, lasso = TRUE, update_nu = (nu_mode == "est"), update_ad = (ext_type != "true"))
  print(paste0("Repetition ", REP[i_rep], " : setup done in ", round((proc.time()[3] - rep_strt_time)/60, 2), " min, running the chain"))
  fit = epi_chain(dat, init, tune, opt)

  theta_draw = fit$theta_draw; lambda_draw = fit$lambda_draw; gamma1_draw = fit$gamma1_draw; gamma2_draw = fit$gamma2_draw
  sig2_draw = fit$sig2_draw; nu_draw = fit$nu_draw; post_summary = fit$post_summary; colnames(post_summary) = c("loglkh", "-KL")
  prob_ad_draw = if (ext_type != "true") fit$prob_ad_draw else array(0, dim = c(n_iter, n_IPD, length(tstar)+1))
  zeta2_draw = fit$zeta2_draw; alpha_draw = fit$alpha_draw
  acc_theta = fit$acc_theta; acc_lambda = fit$acc_lambda; acc_gamma1 = fit$acc_gamma1; acc_gamma2 = fit$acc_gamma2; acc_sig2 = fit$acc_sig2; acc_nu = fit$acc_nu; acc_ad = fit$acc_ad

  # trace plots
  if (REP[i_rep] %in% plot_REP) {
    png(file=paste0(Folder, "plots/Rep", REP[i_rep], "_theta.png"), width=1000, height=3000, pointsize=25)
    par(mfrow=c(length(true_theta),1), mai=c(0.8,0.8,0.6,0.6), mgp = c(1.5, 0.5, 0))
    for(j in 1:length(true_theta)) { plot(theta_draw[,j], type="l", ylab=paste0("theta", j, " (", names(true_theta)[j], ")")); abline(h=mean(theta_draw[(burnin+1):n_iter,j]), col="gold", lwd=3); abline(h=true_theta[j], col="red", lwd=3); abline(v=burnin, col="blue", lwd=3); abline(h=theta_cox[j], col="green", lwd=3) }
    dev.off()
    png(file=paste0(Folder, "plots/Rep", REP[i_rep], "_gamma1_gamma2_sig2_nu.png"), width=1000, height=3400, pointsize=25)
    par(mfrow=c(p_gamma1+p_gamma2+2,1), mai=c(0.8,0.8,0.6,0.6), mgp = c(1.5, 0.5, 0))
    for(gg in 1:p_gamma1) { plot(gamma1_draw[,gg], type="l", ylab=paste0("gamma1_", gg)); abline(h=mean(gamma1_draw[(burnin+1):n_iter,gg]), col="gold", lwd=3); abline(h=true_gamma1[gg], col="red", lwd=3); abline(v=burnin, col="blue", lwd=3) }
    for(ee in 1:p_gamma2) { plot(gamma2_draw[,ee], type="l", ylab=paste0("gamma2_", ee)); abline(h=mean(gamma2_draw[(burnin+1):n_iter,ee]), col="gold", lwd=3); abline(h=true_gamma2[ee], col="red", lwd=3); abline(v=burnin, col="blue", lwd=3) }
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

  save_obj = c("true_theta", "true_gamma1", "true_gamma2", "true_sig2", "weibull_rho", "weibull_nu", "true_basehaz_nu", "theta_draw", "lambda_draw", "gamma1_draw", "gamma2_draw", "sig2_draw", "nu_draw",
               "prob_ad_draw", "post_summary", "prob_true_interval", "theta_cox", "rep_time_min", "sort_idx", "risk_post_mean", "risk_post_sd",
               "acc_theta", "acc_lambda", "acc_gamma1", "acc_gamma2", "acc_sig2", "acc_nu", "acc_ad", "n_iter", "burnin", "ext_type", "n_EXT", "nu_mode",
               "zeta2_draw", "alpha_draw", "center_const", "true_gamma1_exact")
  if (ext_type != "true") save_obj = c(save_obj, "nom_prob_hat", "dir_param_IPD")
  save( list = save_obj, file = paste0(Folder, "Rep", REP[i_rep], ".RData") )

} # for(i_rep in 1:n_rep)

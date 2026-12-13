rm(list=ls())

# Internal-only Bayesian analysis for Setting2-1 (final design ; the data have 500 replications, the validation data are not used here) : the true outcome model has NO Z2:X5 interaction (theta = X1-X6, Z1, Z2 : p = 8) ; otherwise identical to the final Setting2-1
# Data : data/SimulData_Setting2-1.RData
# Folder structure : Setting2-1/{code, data, IPD, ...}
Setting = "Setting2-1"
Root = Sys.getenv("SIMUL_ROOT", "./")   # on another machine : export SIMUL_ROOT=/path/to/simul/  (with the trailing slash)
Folder_data = paste0(Root, Setting, "/data/")
Folder = paste0(Root, Setting, "/IPD/")    # raw draws (Rep#.RData) and plots (plots/) ; summarized by Setting2-1_Summary.R
dir.create(paste0(Folder, "plots"), showWarnings = FALSE, recursive = TRUE)
data_file = paste0(Folder_data, "SimulData_", Setting, ".RData")                     # the 500 replications (made by SimulData_Setting2-1.R)
if (!file.exists(data_file)) data_file = paste0(Folder_data, "SimulData_", Setting, "_subset.RData")   # otherwise the stored subset (replication 1 only)
load(data_file)
plot_REP = c(1:10)     # replications for which the trace plots are made
rep_no = 1            # replication to run (1-500) ; or "Rscript <this script> <rep_no>"
args = commandArgs(trailingOnly = TRUE)
if (length(args) == 1) rep_no = as.numeric(args[1])
REP = rep_no
n_rep = length(REP)



library(parallel)

#num_cores <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK"))
#num_cores = 20;

# Run simulations in parallel across the available cores ------------------
#results <- mclapply(REP1, function(i_rep) {

  library(mvtnorm)
  library(survival)
  library(muhaz)
  library(stats)
  library(invgamma)
  library(parallel)
  library(nnet)
  library(splines)
  library(MCMCpack)

  ##### Functions #####
  # dat_IPD columns: 1 = time, 2:(p_theta+1) = covariates (X1-X6, Z1, Z2, Z2*X5), p_theta+2 = delta
  col_x = 2:(p_theta+1)

  # X : covariate matrix, delta : event indicator, lambda : baseline hazard (0 for censored), logsurv : log_baseline_surv (all sorted by time)
  loglkh_IPD = function(X, delta, lambda, logsurv, theta) {
    exp_theta_X = as.vector( exp(X %*% as.vector(theta)) )
    
    # hazard (delta==1)
    fail = which(delta==1)
    term1 = log( 1 - (1-lambda[fail])^exp_theta_X[fail] )
    # survival 
    term2 = logsurv * exp_theta_X
    
    return(sum(term1, term2))
  }

  n_iter = 5000;
  burnin = 2000;
  stepsize_theta = c(rep(0.4, 6), 0.5, 0.8) / 1
  V_theta = diag(10000, nrow = p_theta, ncol = p_theta)


  ########## Repetition ##########

  format(Sys.time(), "%a %b %d %X %Y")
  strt_time = Sys.time()

  library(mvtnorm)
  library(survival)
  library(muhaz)
  library(stats)
  library(invgamma)

  for(i_rep in 1:n_rep){
  #i_rep = 1
  
  # skip the repetitions that are already done (the raw draws are saved at the end of each repetition)
  if (file.exists(paste0(Folder, "Rep", REP[i_rep], ".RData"))) { print(paste0("Repetition ", REP[i_rep], " is already done: skipped")); next }

  rep_strt_time = proc.time()[3];   # start of the repetition (run time includes the external-model fitting)

  set.seed(REP[i_rep]*100)

  n_IPD = 100;

  dat_IPD = as.data.frame(SimulData[[REP[i_rep]]]$dat_cube[1,1:n_IPD,c("time", paste0("X",1:6), "Z1", "Z2", "delta")])
  dat_IPD = dat_IPD[, c("time", paste0("X",1:6), "Z1", "Z2", "delta")]
  sort_idx = order(dat_IPD[,"time"])   # position of the sorted subjects in the original order (columns of SimulData risk_cube / dat_cube)
  dat_IPD = dat_IPD[ sort_idx, ] # DATA should be sorted as the order of time (y)
  fail_num = sum(dat_IPD$delta)

  # variance parameter for beta prior ;
  alpha_prior = 1/2
  c_betavar = 0.125
  #stepsize_lambda = ( dat_IPD$time[which(dat_IPD$delta==1)] * 0.5 )^1.5  # seq(from=0.03,to=0.25, length.out = fail_num)
  stepsize_lambda = seq(from = 0.02, to = 0.15, length.out = n_IPD)
  lambda_vec = rep(0, n_IPD);
  lambda_vec[dat_IPD$delta==1] = 1/fail_num

  
  ### Initial values;
  theta_vec = true_theta;

  coxfit = coxph(Surv(time, delta) ~ X1 + X2 + X3 + X4 + X5 + X6 + Z1 + Z2, data=dat_IPD)
  theta_cox = summary(coxfit)$coefficient[,1]

  baseline_haz = dat_IPD[,c("time","delta")]
  lambda = rep(0, n_IPD);
  lambda[which(baseline_haz$delta==1)] = 1/fail_num
  log_baseline_surv = cumsum( c(0, log(1-lambda)[-(n_IPD)]) )

  cumsum_delta = rep(0, n_IPD);
  cumsum_delta[which(baseline_haz$delta==1)] = cumsum(baseline_haz$delta[which(baseline_haz$delta==1)])

  # matrices / vectors used in the MCMC (data frame operations such as merge() and dat_IPD[ll,] are slow)
  X_IPD = as.matrix(dat_IPD[,col_x]); delta_IPD = dat_IPD$delta
  lambda_vec = lambda   # baseline hazard (0 for censored)

  loglkh = loglkh_IPD(X = X_IPD, delta = delta_IPD, lambda = lambda_vec, logsurv = log_baseline_surv, theta = theta_vec)
  logprior.theta = sum( dnorm(theta_vec, mean = rep(0, p_theta), sd = sqrt(diag(V_theta)), log = T) )
  logprior.lambda = dbeta( 1/fail_num, shape1 = c_betavar*alpha_prior, shape2 = c_betavar*(1-alpha_prior), log=T)


  ##### MCMC start #####
  theta_draw = matrix(NA, nrow = n_iter, ncol = p_theta)
  lambda_draw = matrix(0, nrow = n_iter, ncol = n_IPD)
  post_summary = matrix(NA, nrow = n_iter, ncol = 2); colnames(post_summary) = c("loglkh", "-KL")
  acc_theta = matrix(0, nrow = n_iter, ncol = p_theta)
  acc_lambda = matrix(0, nrow = n_iter, ncol = n_IPD)

  prev_time = proc.time()[3];

  for(i_iter in 1:n_iter){
    #i_iter= 1

    # Update theta one by one
    for(j in 1:p_theta){
      #j=1
      theta_q = theta_vec;
      theta_q[j] = rnorm(1, mean = theta_vec[j], sd = stepsize_theta[j])

      loglkh_q = loglkh_IPD(X = X_IPD, delta = delta_IPD, lambda = lambda_vec, logsurv = log_baseline_surv, theta = theta_q)
      logprior.theta_q = sum( dnorm(theta_q, mean = rep(0, p_theta), sd = sqrt(diag(V_theta)), log = T) )

      logden = loglkh + logprior.theta
      lognum = loglkh_q + logprior.theta_q

      if( log(runif(1)) < (lognum - logden) ) {
        theta_vec = theta_q;
        loglkh = loglkh_q;
        logprior.theta = logprior.theta_q;
        acc_theta[i_iter,j] = 1;
      }
      theta_draw[i_iter,j] = theta_vec[j]
    } # for(j in 1:p_theta)


    # Update lambda one by one
    theta_X = as.vector( X_IPD %*% theta_vec ); exp_theta_X = exp(theta_X)
    sum_exp_theta_X_after = c( rev(cumsum(rev(exp_theta_X)))[-1], 0 )   # sum of exp(theta_X) over the subjects after ll
    for (ll in rev(which(delta_IPD == 1))) {
      #ll = 53
      theta_X_i = theta_X[ll]
      sum_exp_theta_X = sum_exp_theta_X_after[ll]
      
      lambda_q = rnorm(1, mean = lambda_vec[ll], sd = stepsize_lambda[ll])
      
      if (lambda_q>0 && lambda_q<1) {
        
        # IPD
        loglkh_tmp = log( 1 - (1-lambda_vec[ll])^exp(theta_X_i) ) + log(1-lambda_vec[ll]) * sum_exp_theta_X
        loglkh_tmp_q = log( 1 - (1-lambda_q)^exp(theta_X_i) ) + log(1-lambda_q) * sum_exp_theta_X
        
        logprior.lambda = dbeta( lambda_vec[ll], shape1 = c_betavar*alpha_prior, shape2 = c_betavar*(1-alpha_prior), log=T)
        logprior.lambda_q = dbeta( lambda_q, shape1 = c_betavar*alpha_prior, shape2 = c_betavar*(1-alpha_prior), log=T)
        
        logden = loglkh_tmp + logprior.lambda
        lognum = loglkh_tmp_q + logprior.lambda_q
        
        if (log(runif(1)) < (lognum - logden)) {
          acc_lambda[i_iter,ll] = 1;
          lambda_vec[ll] = lambda_q;
        }
      }
      
    }
    # KL : ll affects all points -> update the baseline survival once after the sweep
    log_baseline_surv = cumsum( c(0, log(1-lambda_vec)[-n_IPD]) )
    lambda_draw[i_iter,] = lambda_vec
    
    loglkh = loglkh_IPD(X = X_IPD, delta = delta_IPD, lambda = lambda_vec, logsurv = log_baseline_surv, theta = theta_vec)
    
    
    ### Save outputs
    iter_end_time = proc.time()[3] ;
    iter_time = iter_end_time - prev_time ;

    if (i_iter %% 1000 == 0){
      accc_theta = round( apply(acc_theta[1:i_iter,],2,sum)/i_iter, 3 );
      accc_lambda = round( apply(acc_lambda[1:i_iter,],2,sum)/i_iter, 2)
      print(paste0( "Repetition = ", REP[i_rep],", Iteration = ", i_iter, " / ", n_iter, ", Acc = ", accc_lambda[15], " ", accc_lambda[20]," ", accc_lambda[30], " ", accc_lambda[40], " ", accc_lambda[55] )) ;
      print(paste0("Acc.theta = ", paste(accc_theta, collapse = ", ") ))
      print(paste0("Time of 1000 iter = ", round(iter_time/60,1), "min"))

      if (REP[i_rep] %in% plot_REP) {
      png(file=paste0(Folder, "plots/Rep", REP[i_rep], "_theta.png"), width=1000, height=3000, pointsize=25)
      par(mfrow=c(p_theta,1), mai=c(0.8,0.8,0.6,0.6), mgp = c(1.5, 0.5, 0)) # b l
      for(j in 1:p_theta) {
        plot(theta_draw[1:i_iter,j], type="l", ylab=paste0("theta", j, " (", names(true_theta)[j], ")")); abline(h=mean(theta_draw[(burnin+1):i_iter,j]), col="gold", lwd=3); abline(h=true_theta[j], col="red", lwd=3); abline(v=burnin, col="blue", lwd=3); abline(h=theta_cox[j], col="green", lwd=3);
      }
      dev.off()

      #png(file=paste0(Folder, "plots/Rep", REP[i_rep], "_lambda.png"), width=1000, height=1600, pointsize=25)
      #par(mfrow=c(5,1), mai=c(0.8,0.8,0.6,0.6), mgp = c(1.5, 0.5, 0)) # b l
      #for(ll in c(15,20,30,40,55)) {
      #  plot(lambda_draw[1:i_iter,ll], type="l", ylab=paste0("lambda at ", ll, "th")); abline(h=mean(lambda_draw[(burnin+1):i_iter,ll]), col="gold", lwd=3); abline(v=burnin, col="blue", lwd=3);
      #}
      #dev.off()
      }

      prev_time = proc.time()[3]
    }

  } # for(i_iter in 1:n_iter)
  
  # risk scores (linear predictors) (X,Z)'theta of the internal subjects : posterior mean and sd over the MC samples after burn-in
  # (same order as dat_IPD, i.e. SimulData risk_cube[1, sort_idx, ] ; the draws are risk_draw = X_IPD %*% t(theta_draw))
  risk_draw = X_IPD %*% t(theta_draw[(burnin+1):n_iter,])
  risk_post_mean = rowMeans(risk_draw); risk_post_sd = apply(risk_draw, 1, sd)
  rm(risk_draw)

  result <- paste("Result of repetition", REP[i_rep])
  rep_time_min <- (proc.time()[3] - rep_strt_time)/60
  print( paste0(REP[i_rep], "th repetiton ",  round(rep_time_min,2), " min") )

  save( true_theta, p_theta, weibull_rho, weibull_nu, theta_draw, lambda_draw, post_summary,
        acc_theta, acc_lambda, n_iter, burnin, theta_cox, rep_time_min, sort_idx, risk_post_mean, risk_post_sd,
        file = paste0(Folder, "Rep", REP[i_rep], ".RData") )


  } # for(i_rep in 1:n_rep)


#}, mc.cores = num_cores, mc.preschedule = FALSE)

rm(list=ls())

# External information of Setting2-1 (the final Setting2-1 without the Z2:X5 interaction) from a RANDOM SURVIVAL FOREST fitted to the external data (n_EXT = 5000, X1-X6 only ; the external times are censored by C | X1, X2 and the administrative time, so the forest is fitted to the censored data).
# For every replication and every internal subject (X) : the interval-wise probabilities ( P(T<=t1*|X), P(t1*<T<=t2*|X), P(T>t2*|X) ) from the forest
# (survival curve at the largest forest time <= t*), its variability from the nonparametric bootstrap of the external data (num_boot forests), and the Dirichlet
# parameters of each internal subject matching the point estimate, the variances and the covariance of the bootstrap (same Dirichlet fit as the other settings).
# The result does not depend on the options of the EPI scripts (true/est external information, known/estimated nu), so it is computed once per replication and read by
# Setting2-1_EPI.R (ext_type = "rsf", n_EXT = 5000).
# Forest : randomForestSRC::rfsrc(Surv(time, delta) ~ X1-X6) with ntree = 100, nodesize = 50 and all the other parameters at the package defaults (mtry = ceiling(sqrt(6)) = 3, nsplit = 10,
#          log-rank splitting, all event times). nodesize was chosen on the ORIGINAL external data of Setting2-2 (replications 1-3 ; same X, Z and T as Setting2-1, only the censoring differs) and is kept here :
#          it minimizes the out-of-bag Brier score at t* and the integrated Brier score
#          (grid nodesize 15-400 x mtry 2, 3, 6 : best nodesize = 50 with the default mtry = 3 ; mtry matters little) and is then fixed in all the bootstrap forests.
#          ntree = 100 : the Monte Carlo noise of the forest is about 9% of the bootstrap variance (3% with 300 trees, but 3 times slower).
#          About 15 s per forest (single thread) -> (1 + num_boot) forests about 5 min per replication.
# Run : set rep_no below (or "Rscript Setting2-1_ExtInfo_RSF.R <rep_no>") ; one replication per run.
# Results : Setting2-1/ExtInfo_RSF/Rep#.RData with prob_ext_interval (100 x 3), prob_ext_var (100 x 3), dir_param_IPD (100 x 3), prob_IPD_boot (num_boot x 100 x 3),
#           in the ORIGINAL order of the internal subjects of the data (the EPI scripts reorder them by survival time).
Setting = "Setting2-1"
Root = Sys.getenv("SIMUL_ROOT", "./")   # on another machine : export SIMUL_ROOT=/path/to/simul/  (with the trailing slash)
Folder_data = paste0(Root, Setting, "/data/")
data_file = paste0(Folder_data, "SimulData_", Setting, ".RData")                     # the 500 replications (made by SimulData_Setting2-1.R)
if (!file.exists(data_file)) data_file = paste0(Folder_data, "SimulData_", Setting, "_subset.RData")   # otherwise the stored subset (replication 1 only)
load(data_file)
Folder = paste0(Root, Setting, "/ExtInfo_RSF/")
dir.create(Folder, showWarnings = FALSE, recursive = TRUE)

n_EXT = 5000; n_IPD = 100
num_boot = 20
ntree = 100; nodesize = 50
rep_no = 1            # replication to run (1-500) ; or "Rscript <this script> <rep_no>"
args = commandArgs(trailingOnly = TRUE)
if (length(args) == 1) rep_no = as.numeric(args[1])
REP = rep_no
n_rep = length(REP)

library(survival); library(randomForestSRC)
options(rf.cores = 1, mc.cores = 1)

# interval-wise probabilities at the internal subjects' X from a forest fitted to the data `dat` (columns X1-X6, time, delta)
rsf_prob = function(dat, Xnew, seed) {
  fit = rfsrc(Surv(time, delta) ~ ., data = dat, ntree = ntree, nodesize = nodesize, forest = TRUE, seed = seed)
  pr = predict(fit, newdata = Xnew)
  ti = sapply(tstar, function(tt) { idx = which(pr$time.interest <= tt); if (length(idx) == 0) NA else max(idx) })
  S = sapply(1:length(tstar), function(k) if (is.na(ti[k])) rep(1, nrow(Xnew)) else pr$survival[, ti[k]])
  P = cbind(1 - S[,1], S[,1] - S[,2], S[,2])
  P = pmax(P, 1e-4); P = P / rowSums(P)                 # keep the probabilities inside (0,1) : the Dirichlet density and the KL need positive probabilities
  colnames(P) = c("p1", "p2", "p3"); return(P)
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

for (i_rep in 1:n_rep) {
  if (file.exists(paste0(Folder, "Rep", REP[i_rep], ".RData"))) { print(paste0("Repetition ", REP[i_rep], " is already done: skipped")); next }
  t0 = proc.time()[3]; set.seed(REP[i_rep]*100)
  dat_EXT = as.data.frame(SimulData[[REP[i_rep]]]$dat_cube[2,1:n_EXT,c(paste0("X",1:6),"time","delta")])
  X_IPD = as.data.frame(SimulData[[REP[i_rep]]]$dat_cube[1,1:n_IPD,paste0("X",1:6)])        # original order of the internal subjects

  prob_ext_interval = rsf_prob(dat_EXT, X_IPD, seed = -(REP[i_rep]*1000))
  prob_IPD_boot = array(0, dim = c(num_boot, n_IPD, length(tstar)+1))
  for (bb in 1:num_boot) {
    dat_boot = dat_EXT[sample(1:n_EXT, n_EXT, replace = TRUE),]
    prob_IPD_boot[bb,,] = rsf_prob(dat_boot, X_IPD, seed = -(REP[i_rep]*1000 + bb))
  }
  prob_ext_var = apply(prob_IPD_boot, 2:3, var)
  dir_param_IPD = matrix(0, nrow = n_IPD, ncol = length(tstar)+1)
  for (i in 1:n_IPD) {
    optim_result <- optim(par = c(1,1,1), fn = Dir_objective_ftn, p_hat = prob_ext_interval[i,], p_hat_var = prob_ext_var[i,], p_hat_cov = var(prob_IPD_boot[,i,]),
                          method = "L-BFGS-B", lower = c(1e-10, 1e-10, 1e-10), control = list(factr = 1e7, maxit = 1000))
    dir_param_IPD[i,] = optim_result$par
  }
  rep_time_min = (proc.time()[3] - t0)/60
  save(prob_ext_interval, prob_ext_var, dir_param_IPD, prob_IPD_boot, num_boot, ntree, nodesize, rep_time_min, file = paste0(Folder, "Rep", REP[i_rep], ".RData"))
  print(paste0(REP[i_rep], "th repetition : ", round(rep_time_min, 2), " min"))
}

# Summary functions of the package EPIcox, used by the *_Summary.R scripts of Setting1, Setting2-1 and Setting2-2.
#
# Contents
#   A. Summaries of one analysis in one replication : summarize_draws (posterior mean / sd / interval) , summarize_est (point estimate / standard error)
#   B. Table over the replications                  : make_table  (True / E(hat) / bias / MSE / Var(hat) / E(Var) [/ E(Var_adj)] / CP [/ CP_adj])
#   D. Prediction performance on the validation data: pred_cox , pred_bayes  (C-index, RMSPE, IBS, ...)
#   E. Variance adjustment of theta (EPI-oracle / EPI analyses)   : info_*  and  varadj_theta
#   F. Output helpers                               : add_rep , write_summary_csv
#
# Conventions
#   * Every analysis of a replication is stored as a data.frame with columns  param / truth / est / sd / lower / upper  ;  lower, upper = est -+ 1.96 sd.
#   * "Bayesian" analyses (IPD, EPI-oracle, EPI) are read from a Rep#.RData loaded into an environment e :  theta_draw, lambda_draw, burnin, n_iter, ...
#   * The internal data dat_IPD are sorted by survival time (the order used in the MCMC) ; X_IPD is its design matrix of the outcome model (columns = theta).


##### A. Summaries of one analysis in one replication #####
# posterior mean / sd / 95% interval of every column of `draws` (after the burn-in)
summarize_draws = function(draws, truth, burnin, param) {
  draws = as.matrix(draws); draws = draws[(burnin + 1):nrow(draws), , drop = FALSE]
  post_mean = unname(colMeans(draws)); post_sd = unname(apply(draws, 2, sd))
  data.frame(param = param, truth = unname(truth), est = post_mean, sd = post_sd, lower = post_mean - 1.96*post_sd, upper = post_mean + 1.96*post_sd)
}

# point estimate with a standard error (Cox ; se = NA when there is none)
summarize_est = function(est, se, truth, param) {
  data.frame(param = param, truth = unname(truth), est = unname(est), sd = unname(se), lower = unname(est - 1.96*se), upper = unname(est + 1.96*se))
}


##### B. Table over the replications #####
# d     : rows of the analysis of all the replications (columns param, truth, est, sd, cover)
# d_adj : the variance-adjusted rows of theta (columns param, sd_adj, cover_adj) or NULL
# One row per parameter ; r = 1, ..., R are the replications, est_r = estimate of the replication (posterior mean ; point estimate for the Cox models),
# sd_r = its standard error (posterior sd ; model-based sd for the Cox models), sd_adj_r = variance-adjusted sd (theta of the EPI analyses only).
#   True        : true value of the parameter
#   E(hat)      : mean_r est_r
#   bias        : E(hat) - True
#   MSE         : mean_r (est_r - True)^2
#   Var(hat)    : empirical variance of est_r over the replications, var_r(est_r)
#   E(Var)      : average posterior (model-based) variance, mean_r sd_r^2
#   E(Var_adj)  : average adjusted variance, mean_r sd_adj_r^2                      (only if d_adj is given ; NA for the parameters that are not adjusted)
#   CP          : coverage probability of est_r -+ 1.96 sd_r  (based on the posterior variance)
#   CP_adj      : coverage probability of est_r -+ 1.96 sd_adj_r (based on the adjusted variance)
# (all on the original scale ; the variances are not multiplied by 10 as in the manuscript tables)
make_table = function(d, d_adj = NULL) {
  params = unique(d$param)
  tab = t( sapply(params, function(p) {
    x = d[d$param == p, ]
    out = c(x$truth[1], mean(x$est), mean(x$est) - x$truth[1], mean((x$est - x$truth)^2), var(x$est), mean(x$sd^2))
    if (!is.null(d_adj)) {
      y = d_adj[d_adj$param == p, ]
      out = c(out, if (nrow(y) > 0) mean(y$sd_adj^2) else NA)
    }
    out = c(out, mean(x$cover))
    if (!is.null(d_adj)) out = c(out, if (nrow(y) > 0) mean(y$cover_adj) else NA)
    out
  }) )
  dimnames(tab) = list(params, c("True", "E(hat)", "bias", "MSE", "Var(hat)", "E(Var)", if (!is.null(d_adj)) "E(Var_adj)", "CP", if (!is.null(d_adj)) "CP_adj"))
  tab
}


##### D. Prediction performance on the validation data #####
# The models are fitted to the internal data and evaluated on the validation data (n_val = 2000, same population as the internal data).
# Measures (no IPCW weighting is used : the validation event times T are known in the simulation) :
#   RMSPE_0.3 / 0.5 / 0.7 : sqrt( mean_i ( S_hat(t | x_i) - S_true(t | x_i) )^2 ) at t = 0.3, 0.5, 0.7, with the true Weibull survival probability S_true = exp( -rho exp(x'theta) t^(1/nu) )
#   IBS                   : integrated Brier score, (1 / t_max) integral_0^t_max mean_i ( 1(T_i > t) - S_hat(t | x_i) )^2 dt, t_max = 1 (trapezoid rule on a grid of 0.05), true event times T_i
#   C_index               : Harrell's C-index of the linear predictor x'theta_hat with the true event times T_i (written C-index in the csv)
# Survival probabilities S_hat(t | x) :
#   Cox       : exp( -H0(t) exp(x'theta_hat) ) with the Breslow baseline hazard H0 of the internal data at theta_hat
#   IPD / EPI : posterior predictive mean of S0_b(t)^exp(x'theta_b), S0_b(t) = prod_{t_j <= t} (1 - lambda_bj)   (thinned draws)
t_eval = c(0.3, 0.5, 0.7)
t_grid = seq(0.05, 1.0, by = 0.05)      # grid of the Brier score (contains t_eval)
t_max = max(t_grid)                     # < administrative censoring time 1.2
col_eval = match(round(t_eval, 8), round(t_grid, 8))

# true survival probabilities S(t | x) on t_grid : n_val x length(t_grid)
surv_true_grid = function(X_val, theta, rho, nu, tgrid = t_grid) exp( -outer(as.vector(rho * exp(X_val %*% theta)), tgrid^(1/nu)) )

# Cox : Breslow baseline hazard of the internal data (time, delta, design X_IPD) at theta
surv_pred_breslow = function(theta, time, delta, X_IPD, X_val, tgrid = t_grid) {
  exp_lp = as.vector( exp(X_IPD %*% theta) )
  ev = sort(unique(time[delta == 1]))
  d  = sapply(ev, function(t) sum(time == t & delta == 1))
  S0 = sapply(ev, function(t) sum(exp_lp[time >= t]))
  H0 = sapply(tgrid, function(t) sum( (d/S0)[ev <= t] ))
  exp( -outer(as.vector(exp(X_val %*% theta)), H0) )
}

# IPD / EPI : posterior predictive survival probabilities (e = raw draws, time = internal times sorted as in the MCMC)
surv_pred_bayes = function(e, time, X_val, tgrid = t_grid, thin = 10) {
  idx = seq(e$burnin + 1, e$n_iter, by = thin)
  idx_t = sapply(tgrid, function(t) sum(time <= t))                 # number of internal times <= t
  S = matrix(0, nrow = nrow(X_val), ncol = length(tgrid))
  for (b in idx) {
    logS0 = c(0, cumsum(log(1 - e$lambda_draw[b, ])))[idx_t + 1]    # log S0_b(t)
    S = S + exp( outer(as.vector(exp(X_val %*% e$theta_draw[b, ])), logS0) )
  }
  S / length(idx)
}

# integrated Brier score from BS(t) on t_grid : trapezoid rule on (0, t_max] with BS(0) = 0
trapz_ibs = function(bs) { tt = c(0, t_grid); bb = c(0, bs); sum( diff(tt) * (bb[-1] + bb[-length(bb)]) / 2 ) / t_max }

# all the measures : S = predicted survival probabilities on t_grid, lp = linear predictor,
# val = list(dat, X, lp_true, S_true) = validation data, its design matrix, true linear predictor / survival probabilities
pred_eval = function(S, lp, val) {
  T_val = val$dat$T                                                        # true (uncensored) event times of the validation subjects
  rmspe = sqrt( colMeans((S - val$S_true)^2) )[col_eval]; names(rmspe) = paste0("RMSPE_", t_eval)
  bs = sapply(seq_along(t_grid), function(k) mean( ((T_val > t_grid[k]) - S[, k])^2 ))
  c_index = unname( concordance(Surv(T, rep(1, length(T))) ~ lp, data = data.frame(T = T_val, lp = lp), reverse = TRUE)$concordance )
  c(rmspe, IBS = trapz_ibs(bs), C_index = c_index)
}

# validation-data objects shared by all the analyses of a replication
make_val = function(dat_val, X_val, true_theta, rho, nu) {
  lp_true = as.vector(X_val %*% true_theta)
  list(dat = dat_val, X = X_val, lp_true = lp_true, S_true = surv_true_grid(X_val, true_theta, rho, nu))
}

# prediction performance of Cox (point estimate theta) and of IPD / EPI-oracle / EPI (raw draws e)
pred_cox = function(theta, dat_IPD, X_IPD, val) {
  pred_eval(S = surv_pred_breslow(theta, dat_IPD$time, dat_IPD$delta, X_IPD, val$X), lp = as.vector(val$X %*% theta), val = val)
}
pred_bayes = function(e, dat_IPD, val) {
  theta_post = colMeans(e$theta_draw[(e$burnin + 1):e$n_iter, ])
  pred_eval(S = surv_pred_bayes(e, dat_IPD$time, val$X), lp = as.vector(val$X %*% theta_post), val = val)
}


##### E. Variance adjustment of theta (EPI-oracle / EPI analyses) #####
# The posterior sd of theta ignores that the external information and the Z | X models are estimated. The adjusted variance is H Info H', with
#   H    = Cov_post( theta , (theta, lambda at the event times, Gamma) )      Gamma = parameters of the Z | X models (draws of the EPI analysis)
#   Info = block-diagonal information of ( (theta, baseline hazard increments) of the Cox model , Gamma )   (evaluated at the posterior mean / the internal data)
# Information of the Z | X working models (internal data, maximum likelihood)
info_gamma_lm    = function(y, W) solve(vcov(lm(y ~ 0 + W)))                                                   # linear model : gamma
info_sig2_lm     = function(y, W) { r = resid(lm(y ~ 0 + W)); length(y) / (2 * mean(r^2)^2) }                # linear model : sigma^2
info_gamma_logit = function(y, W) solve(vcov(glm(y ~ 0 + W, family = binomial)))                              # logistic model : gamma

# Information of (theta, increments of the baseline hazard at the event times) of the Cox model
# X : design matrix, time / status : observed time and event indicator, incre.haz : baseline hazard increments at the event times (ordered by time)
info_opera_fun = function(X, time, status, incre.haz, theta) {
  p = ncol(X)
  times = sort(unique(time[status == 1])); m = length(times)          # event times
  exp_eta = as.numeric( exp(X %*% theta) )
  info_betabeta = matrix(0, p, p); info_betaLam = matrix(0, p, m); info_LamLam = rep(0, m)
  for (j in 1:m) {
    risk = which(time >= times[j])                                     # risk set at the j-th event time
    Xr = X[risk, , drop = FALSE]; exp_eta_risk = exp_eta[risk]
    w = exp_eta_risk * incre.haz[j]                                    # Breslow cumulative hazard increment
    info_betabeta = info_betabeta + t(Xr) %*% (Xr * w)
    info_betaLam[, j] = colSums(Xr * exp_eta_risk)
    info_LamLam[j] = sum(time[risk] == times[j] & status[risk] == 1) / (incre.haz[j]^2)
  }
  rbind( cbind(info_betabeta, info_betaLam), cbind(t(info_betaLam), diag(info_LamLam)) )
}

# e : raw draws of an EPI-oracle / EPI analysis ; Z_models = list(Gamma_draw = draws of Gamma, Info_Z = information of Gamma) (defined in the setting script)
varadj_theta = function(e, dat_IPD, X_IPD, Z_models, true_theta, param_theta) {
  post = (e$burnin + 1):e$n_iter
  theta_mcmc  = e$theta_draw[post, ]
  lambda_mcmc = e$lambda_draw[post, which(dat_IPD$delta == 1)]
  gamma_mcmc  = Z_models$Gamma_draw[post, ]
  theta_mean = colMeans(theta_mcmc); incre.haz = colMeans(lambda_mcmc)

  H    = cbind(cov(theta_mcmc), cov(theta_mcmc, lambda_mcmc), cov(theta_mcmc, gamma_mcmc))
  Info = bdiag( info_opera_fun(X_IPD, dat_IPD$time, dat_IPD$delta, incre.haz, theta_mean), Z_models$Info_Z )
  sd_adj = sqrt( diag( as.matrix(H %*% Info %*% t(H)) ) )

  data.frame(param = param_theta, truth = unname(true_theta), est = unname(theta_mean), sd_post = unname(sqrt(diag(cov(theta_mcmc)))),
             sd_adj = unname(sd_adj), lower_adj = unname(theta_mean - 1.96*sd_adj), upper_adj = unname(theta_mean + 1.96*sd_adj))
}


##### F. Output helpers #####
# load a Rep#.RData into a new environment ; NULL (with a warning) if the file does not exist or cannot be read (e.g. it is still being written)
load_rep = function(file) {
  if (!file.exists(file)) return(NULL)
  e = new.env()
  ok = tryCatch({ load(file, envir = e); TRUE }, error = function(err) { warning(paste0("cannot read ", file, " : skipped")); FALSE })
  if (ok) e else NULL
}

# append the rows of one analysis of replication `rep` to the list l
add_rep = function(l, rep, method, d) { l[[length(l) + 1]] = data.frame(rep = rep, method = method, d); l }

# write the tables of `models` (rows = parameters) into one csv file (column 'model')
# one csv with the tables of `models` ; labels = named vector (analysis name -> label written in the column `model`)
write_summary_csv = function(summary_list, models, file, labels = NULL) {
  models = intersect(models, names(summary_list))
  if (length(models) == 0) return(invisible(NULL))
  lab = function(m) if (!is.null(labels) && m %in% names(labels)) unname(labels[m]) else m
  tab = do.call(rbind, lapply(models, function(m) data.frame(model = lab(m), param = rownames(summary_list[[m]]), summary_list[[m]], check.names = FALSE, row.names = NULL)))
  write.csv(tab, file = file, row.names = FALSE)
}

rm(list = ls())

# [Setting2-2] Analysis of the data with a shifted EXTERNAL covariate distribution (X1 ~ centered Gamma(4,1), X2 ~ t5 ; see SimulData_Setting2-2.R).

# Summary of Setting2-2 (shifted external covariate distribution) : EPI-oracle and EPI, and the internal-only analyses (Cox PH, Internal-only Bayesian).
# Run : "Rscript Setting2-2_Summary.R" (all 500 replications) or "Rscript Setting2-2_Summary.R 50" (replications 1-50). Missing folders / files are skipped.
#
# Analyses (name = folder with the raw draws Rep#.RData)  ->  label written in the column `model` of the csv files
#   Cox          : Cox PH            : Cox model fitted to the internal data (full model X1, X2, Z)   (from SimulData)
#   Cox_reduced  : Cox_reduced       : Cox model fitted to the internal data (reduced model X1, X2 only, i.e. without the variables missing in the external model)
#   IPD          : Internal-only Bayesian : discrete-hazard Bayesian Cox model of the internal data only                  (IPD/)
#   EPI_oracle               : EPI-oracle
#   EPI_cox500    : EPI (cox500)
#   (EPI-oracle = EPI with the TRUE external information ; EPI = EPI with the external information estimated from the external data ; the baseline-hazard shift nu is estimated in EPI)
#
# Output (results/)
#   Setting2-2_summary_IPD.csv        : Cox PH / Cox_reduced / Internal-only Bayesian
#   Setting2-2_summary_<file>.csv     : one table per EPI-oracle / EPI analysis ; <file> = EPI_oracle, EPI_cox500
#   Both have one row per parameter (param) : theta_* (outcome model), and, for EPI-oracle / EPI, gamma_* (working model of Z | X), sig2 (variance of Z | X) and nu (baseline-hazard shift, EPI only) and the columns
#       True      true value
#       E(hat)    mean over the replications of the estimate (posterior mean ; point estimate for the Cox models)
#       bias      E(hat) - True
#       MSE       mean over the replications of (estimate - True)^2
#       Var(hat)  empirical variance of the estimates over the replications
#       E(Var)    average (over the replications) posterior variance, i.e. squared posterior sd (model-based variance for the Cox models)
#       E(Var_adj) average adjusted variance of theta (accounts for the estimation of the external information / Z | X models ; EPI-oracle / EPI only ; NA for gamma, sig2, nu)
#       CP        coverage probability of estimate -+ 1.96 sd based on the posterior variance
#       CP_adj    coverage probability based on the adjusted variance
#   Setting2-2_summary_pred.csv       : prediction performance on the validation data (n = 2000), mean over the replications :
#       RMSPE_0.3, RMSPE_0.5, RMSPE_0.7 (root mean squared prediction error of the survival probability at t = 0.3, 0.5, 0.7), IBS (integrated Brier score), C-index
#       (computed with the true event times of the validation data, no IPCW weighting ; see EPIcox/R/summary_functions.R, section D)
#   Setting2-2_summary.RData          : all the per-replication tables and the summary tables


##### 0. Settings #####
Setting = "Setting2-2"
Setting_orig = Setting          # IPD and EPI_oracle (EPI-oracle) are run in this setting (Setting2-2_IPD.R, Setting2-2_EPI_oracle.R)
reuse = character(0)
Root = Sys.getenv("SIMUL_ROOT", "./")   # on another machine : export SIMUL_ROOT=/path/to/simul/  (with the trailing slash)
Folder_results = paste0(Root, Setting, "/results/"); dir.create(Folder_results, showWarnings = FALSE, recursive = TRUE)

REP = 1:500
args = commandArgs(trailingOnly = TRUE)
if (length(args) == 1) REP = 1:as.numeric(args[1])
n_IPD = 100; n_val = 2000

# analyses of the proposed method (folder names)
EPI_oracle_methods    = c("EPI_oracle")                                  # EPI-oracle
EPI_methods = c("EPI_cox500")      # EPI
model_label = c(Cox = "Cox PH", Cox_reduced = "Cox_reduced", IPD = "Internal-only Bayesian",
  EPI_oracle = "EPI-oracle", EPI_cox500 = "EPI (cox500)")
do_varadj = TRUE        # variance adjustment of theta for the EPI-oracle / EPI analyses

library(EPIcox); library(survival); library(Matrix)      # summary functions of the package EPIcox

# outcome model : design matrix of theta (X1, X2, Z) from a data.frame with the columns X1, X2, Z
design_fn = function(d) as.matrix(d[, c("X1", "X2", "Z")])

# names of the Z | X coefficients  (EPI-oracle : Z | 1, X1, X2 ;  EPI : Z | 1, X1, X2, X1*X2, X1^2, X2^2, x3, x4 with the quadratic terms centered, x3 / x4 = noise covariates)
names_gamma_oracle    = c("1", "X1", "X2")
names_gamma_EPI = c("1", "X1", "X2", "X1*X2", "X1^2", "X2^2", "x3", "x4")

# parameters of a EPI-oracle / EPI analysis : theta, gamma (Z | X), sig2 and, if estimated, the baseline hazard shift nu
summarize_EPI = function(e, extension) rbind(
  summarize_draws(e$theta_draw, e$true_theta, e$burnin, paste0("theta_", names(e$true_theta))),
  summarize_draws(e$gamma_draw, e$true_gamma, e$burnin, paste0("gamma_", if (extension) names_gamma_EPI else names_gamma_oracle)),
  summarize_draws(e$sig2_draw,  e$true_sig2,  e$burnin, "sig2"),
  if (e$nu_mode == "est") summarize_draws(e$nu_draw, e$true_basehaz_nu["External"], e$burnin, "nu") )

# Z | X working model of a EPI-oracle / EPI analysis (for the variance adjustment) : draws and information of Gamma = (gamma, sig2)
#   x3, x4 (noise covariates of the extension) and the centering constants of its quadratic terms are saved in the Rep file
Z_models = function(e, d, extension) {
  W = if (extension) cbind(1, d$X1, d$X2, d$X1*d$X2 - e$center_const[1], d$X1^2 - e$center_const[2], d$X2^2 - e$center_const[3], e$x3, e$x4) else cbind(1, d$X1, d$X2)
  list(Gamma_draw = cbind(e$gamma_draw, e$sig2_draw), Info_Z = bdiag(info_gamma_lm(d$Z, W), info_sig2_lm(d$Z, W)))
}


##### 1. Data #####
D = new.env(); load(paste0(Root, Setting, "/data/SimulData_", Setting, ".RData"), envir = D)
SimulData = D$SimulData; true_theta = D$true_theta; weibull_rho = D$weibull_rho; weibull_nu = D$weibull_nu
param_theta = paste0("theta_", names(true_theta))
param_beta  = paste0("beta_", c("X1", "X2"))
# target of the reduced (X-only, misspecified) Cox model : limit of its estimate = mean of the reduced-model estimates in the external samples (n = 5000) over the datasets
beta_true = rowMeans( sapply(SimulData, function(s) s$beta_mat[2, ]) )


##### 2. Per-replication summaries #####
summ_list = list()   # rep / method / param / truth / est / sd / lower / upper
adj_list  = list()   # variance-adjusted summaries of theta (EPI-oracle, EPI)
pred_list = list()   # prediction performance on the validation data
time_list = list()   # run time (min)

for (rep in REP) {
  file_IPD = paste0(Root, Setting_orig, "/IPD/Rep", rep, ".RData")
  file_EPI  = setNames( paste0(Root, ifelse(c(EPI_oracle_methods, EPI_methods) %in% reuse, Setting_orig, Setting), "/", c(EPI_oracle_methods, EPI_methods), "/Rep", rep, ".RData"), c(EPI_oracle_methods, EPI_methods) )
  if (!file.exists(file_IPD) && !any(file.exists(file_EPI))) next

  # internal data sorted by time (as in the MCMC), its design matrix
  dat_IPD = as.data.frame(SimulData[[rep]]$dat_cube[1, 1:n_IPD, ])
  sort_idx = order(dat_IPD$time); dat_IPD = dat_IPD[sort_idx, ]
  X_IPD = design_fn(dat_IPD)

  # validation data : design, true linear predictor / survival probabilities, censoring survival
  dat_val = as.data.frame(SimulData[[rep]]$dat_cube[3, 1:n_val, ])
  val = make_val(dat_val, design_fn(dat_val), true_theta, weibull_rho, weibull_nu)

  ### Cox, Cox_reduced (fitted in SimulData) and IPD
  e = load_rep(file_IPD)
  if (!is.null(e)) {
    theta_cox = SimulData[[rep]]$theta_mat[1, ]
    summ_list = add_rep(summ_list, rep, "Cox",         summarize_est(theta_cox, sqrt(SimulData[[rep]]$theta_var_mat[1, ]), true_theta, param_theta))
    summ_list = add_rep(summ_list, rep, "Cox_reduced", summarize_est(SimulData[[rep]]$beta_mat[1, ], sqrt(SimulData[[rep]]$beta_var_mat[1, ]), beta_true, param_beta))
    summ_list = add_rep(summ_list, rep, "IPD",         summarize_draws(e$theta_draw, true_theta, e$burnin, param_theta))
    pred_list = add_rep(pred_list, rep, "IPD", as.data.frame(t(pred_bayes(e, dat_IPD, val))))
    time_list = add_rep(time_list, rep, "IPD", data.frame(time_min = e$rep_time_min))
  }

  ### EPI-oracle and EPI
  for (m in c(EPI_oracle_methods, EPI_methods)) {
    e = load_rep(file_EPI[m]); if (is.null(e)) next
    summ_list = add_rep(summ_list, rep, m, summarize_EPI(e, extension = m %in% EPI_methods))
    pred_list = add_rep(pred_list, rep, m, as.data.frame(t(pred_bayes(e, dat_IPD, val))))
    time_list = add_rep(time_list, rep, m, data.frame(time_min = e$rep_time_min))
    if (do_varadj) adj_list = add_rep(adj_list, rep, m, varadj_theta(e, dat_IPD, X_IPD, Z_models(e, dat_IPD, extension = m %in% EPI_methods), true_theta, param_theta))
  }
  if (rep %% 50 == 0) print(paste0("Repetition ", rep, " summarized"))
}

SummaryTable = do.call(rbind, summ_list); SummaryTable$cover = (SummaryTable$lower <= SummaryTable$truth) & (SummaryTable$truth <= SummaryTable$upper)
AdjTable = if (length(adj_list) > 0) do.call(rbind, adj_list) else NULL
if (!is.null(AdjTable)) AdjTable$cover_adj = (AdjTable$lower_adj <= AdjTable$truth) & (AdjTable$truth <= AdjTable$upper_adj)
PredTable = do.call(rbind, pred_list); TimeTable = do.call(rbind, time_list)
print( table(unique(SummaryTable[, c("rep", "method")])$method) )     # number of replications per analysis


##### 3. Tables #####
methods = intersect(c("Cox", "Cox_reduced", "IPD", EPI_oracle_methods, EPI_methods), unique(SummaryTable$method))
summary_list = list()
for (m in methods) {
  d_adj = if (m %in% c(EPI_oracle_methods, EPI_methods) && !is.null(AdjTable)) AdjTable[AdjTable$method == m, ] else NULL
  summary_list[[m]] = make_table(SummaryTable[SummaryTable$method == m, ], d_adj)
  print(m); print( round(summary_list[[m]], 4) )
}
write_summary_csv(summary_list, c("Cox", "Cox_reduced", "IPD"), paste0(Folder_results, Setting, "_summary_IPD.csv"), labels = model_label)
for (m in c(EPI_oracle_methods, EPI_methods)) write_summary_csv(summary_list, m, paste0(Folder_results, Setting, "_summary_", m, ".csv"), labels = model_label)

# prediction performance : mean over the replications (Internal-only Bayesian, EPI-oracle, EPI)
pred_cols = c("RMSPE_0.3", "RMSPE_0.5", "RMSPE_0.7", "IBS", "C_index")
pred_summary = aggregate(PredTable[, pred_cols], by = list(method = PredTable$method), FUN = mean)
pred_summary = pred_summary[match(intersect(methods, pred_summary$method), pred_summary$method), ]
pred_out = data.frame(model = model_label[pred_summary$method], pred_summary[, pred_cols], check.names = FALSE, row.names = NULL)
names(pred_out)[names(pred_out) == "C_index"] = "C-index"
print("Prediction on the validation data"); print(pred_out, digits = 3, row.names = FALSE)
write.csv(pred_out, file = paste0(Folder_results, Setting, "_summary_pred.csv"), row.names = FALSE)

print("Mean run time per replication (seconds)"); print( transform(aggregate(time_min ~ method, data = TimeTable, FUN = mean), time_sec = 60 * time_min) )

save(SummaryTable, AdjTable, summary_list, PredTable, pred_out, TimeTable, file = paste0(Folder_results, Setting, "_summary.RData"))

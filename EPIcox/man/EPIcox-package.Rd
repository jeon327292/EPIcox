\name{EPIcox-package}
\alias{EPIcox-package}
\alias{EPIcox}
\alias{epi_chain}
\alias{epi_eval}
\alias{make_table}
\alias{varadj_theta}
\alias{pred_bayes}
\alias{pred_cox}
\title{External-Prediction-Informed Bayesian Cox Model (EPI)}
\description{
MCMC chain of EPI written in Rcpp, and the functions used to summarize the simulation study.
}
\usage{
epi_chain(dat, init, tune, opt)
epi_eval(dat, par)
}
\arguments{
  \item{dat}{list with the data of the chain: internal survival data and design matrices, the external risk
    predictions (Dirichlet parameters) and the prior settings (see \code{Setting*/code/Setting*_EPI.R}).}
  \item{init}{list of the starting values.}
  \item{tune}{list of the random-walk step sizes.}
  \item{opt}{list of options: \code{n_iter}, \code{lasso} (adaptive Bayesian LASSO on the working model of the
    covariate), \code{update_nu} (estimate the baseline-hazard shift of the external population),
    \code{update_ad} (update the latent external probabilities; \code{FALSE} fixes them at the true values: EPI-oracle).}
  \item{par}{list of parameter values at which the log-likelihood and the KL term are evaluated.}
}
\details{
Random numbers come from R's generator, so \code{set.seed()} controls the chain.
Summary functions: \code{summarize_draws}, \code{summarize_est}, \code{make_table} (True, E(hat), bias, MSE,
Var(hat), E(Var), E(Var_adj), CP, CP_adj), \code{pred_cox}, \code{pred_bayes} (RMSPE at 0.3, 0.5, 0.7, IBS, C-index),
\code{varadj_theta} (variance adjustment of the outcome-model coefficients), \code{write_summary_csv}.
Their definitions are documented in the source, \code{R/summary_functions.R}.
}
\value{
\code{epi_chain} returns a list with the posterior draws and the acceptance rates.
}
\examples{
## see Setting1/code/Setting1_EPI_oracle.R
}

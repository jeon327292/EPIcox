# Setting 1: true external information, correct model, homogeneous populations

* Data (`code/SimulData_Setting1.R`): X1, X2 ~ U(-0.5, 0.5); Z | X ~ N(0.5 X1 + 0.5 X2, 0.1); Weibull outcome (rho = sqrt(2), kappa = 0.5), log HR = 0.5 X1 - 0.5 X2 + 0.5 Z;
  censoring C ~ Exp(0.3) plus administrative censoring at 1.2; no baseline-hazard shift (internal = external = validation).
  Internal n = 100, external n = 10000, validation n = 2000, 500 replications; prediction times t* = (0.3, 0.7).
* **EPI-oracle**: EPI with the **true** external information and the known baseline-hazard shift (`Setting1_EPI_oracle.R`).

(`<rep_no>` = 1,...,500, one replication per run; see the top-level README.)

```bash
Rscript Setting1/code/SimulData_Setting1.R
Rscript Setting1/code/Setting1_IPD.R <rep_no>           # internal-only Bayesian analysis  -> Setting1/IPD/
Rscript Setting1/code/Setting1_EPI_oracle.R <rep_no>    # EPI-oracle                       -> Setting1/EPI_oracle/
Rscript Setting1/code/Setting1_Summary.R                                 # -> Setting1/results/ (see "Results" in the top-level README)
```

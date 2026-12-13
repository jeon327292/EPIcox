# Setting 2-1: more covariates, estimated external information (EPI-oracle and full extension)

* Data (`code/SimulData_Setting2-1.R`): covariates X1-X6, a continuous Z1 and a binary Z2 (generated before the outcome); the outcome model has
  theta = (0.25, -0.25, 0.2, -0.2, 0.15, -0.15, 0.6, -0.6) for (X1-X6, Z1, Z2) (p = 8, no interaction); censoring depends on (X1, X2); baseline-hazard shift nu0 = 0.5 in the external population.
  Internal n = 100, external n = 5000, validation n = 2000, 500 replications, t* = (0.3, 0.7).
* **EPI-oracle**: true external information (`Setting2-1_EPI_oracle.R`; the known baseline-hazard shift nu = 0.5).
* **EPI (full extension)**: external information estimated from the first n_EXT = 500 external subjects by a multinomial logit model (bootstrap + Dirichlet), baseline shift estimated,
  over-specified Z1 working model with a Bayesian adaptive LASSO (`Setting2-1_EPI.R` with `ext_type = "est"`).
* **EPI with a random survival forest** external model (n_EXT = 5000, censored external data): run `Setting2-1_ExtInfo_RSF.R` first, then `Setting2-1_EPI.R` with `ext_type = "rsf"` (edit this line at the top of the script).

(`<rep_no>` = 1,...,500, one replication per run; see the top-level README.)

```bash
Rscript Setting2-1/code/SimulData_Setting2-1.R
Rscript Setting2-1/code/Setting2-1_IPD.R <rep_no>                  # -> Setting2-1/IPD/
Rscript Setting2-1/code/Setting2-1_EPI_oracle.R <rep_no>           # EPI-oracle                   -> Setting2-1/EPI_oracle/
Rscript Setting2-1/code/Setting2-1_EPI.R <rep_no>                  # EPI (multinomial, ext_type = "est") -> Setting2-1/EPI_multinom500/
Rscript Setting2-1/code/Setting2-1_ExtInfo_RSF.R <rep_no>          # RSF external information     -> Setting2-1/ExtInfo_RSF/
#   then set ext_type = "rsf" at the top of Setting2-1_EPI.R :
Rscript Setting2-1/code/Setting2-1_EPI.R <rep_no>                  # EPI (RSF)                    -> Setting2-1/EPI_rsf5000/
Rscript Setting2-1/code/Setting2-1_Summary.R                       # -> Setting2-1/results/ (see "Results" in the top-level README)
```

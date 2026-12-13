# Setting 2-2: shifted external covariate distribution, Cox external model, full extension

* Data (`code/SimulData_Setting2-2.R`, stand-alone): X1, X2 ~ N(0, [1 0.15; 0.15 1]) in the internal and validation populations; Z | X ~ N(0.3 X1 + 0.3 X2, 1); Weibull outcome (rho = sqrt(2), shape 0.5),
  log HR = 0.5 X1 - 0.5 X2 + 0.5 Z; baseline-hazard shift nu = 0.5 in the external population; censoring C | X ~ Exp(0.09577 exp(0.5 X1 - 0.5 X2)) plus administrative censoring at 1.2.
  Internal n = 100, external n = 5000, validation n = 2000, 500 replications, t* = (0.3, 0.7).
* The external population has a **different covariate distribution**: X1 ~ Gamma(4, 1) - 4, X2 ~ t5 (both centred at 0), same conditional models given X.
  The external information is the reduced Cox model (X1, X2) fitted on the first n_EXT = 500 external subjects.
* Analyses: IPD (internal only), EPI-oracle (true external information), **EPI** (full extension) (estimated information, estimated nu).
* The data script generates the internal and validation data in the same random-number stream as the version with an unshifted external population, so the internal and validation
  data are those of the study (checked against the stored study data: all 500 replications agree to 1e-14, the remaining difference is floating-point rounding of the linear-algebra library).

(`<rep_no>` = 1,...,500, one replication per run; see the top-level README.)

```bash
Rscript Setting2-2/code/SimulData_Setting2-2.R
Rscript Setting2-2/code/Setting2-2_IPD.R <rep_no>                  # -> Setting2-2/IPD/
Rscript Setting2-2/code/Setting2-2_EPI_oracle.R <rep_no>           # EPI-oracle  -> Setting2-2/EPI_oracle/
Rscript Setting2-2/code/Setting2-2_EPI.R <rep_no>                  # EPI         -> Setting2-2/EPI_cox500/
Rscript Setting2-2/code/Setting2-2_Summary.R                       # -> Setting2-2/results/ (see "Results" in the top-level README)
```

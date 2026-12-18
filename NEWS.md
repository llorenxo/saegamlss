# saegamlss 1.2.0

## Estimation

* `est_saegamlss()` takes as `nonsample` the non-sampled units only.
* Areas without sampled units are estimated through the fixed part of the model.
* `tau.fix` and `nu.fix` fit the Singh-Maddala and Dagum distributions as special cases of the GB2.
* Predictions are computed once for all the distribution parameters.

## MSE

* `mse_saegamlss()` builds the covariate matrices and the inverse link functions from the fitted model; `l`, `Iden` and `cov1`-`cov4` are optional. By default `Iden` is `TRUE` when the link function of mu is the identity.
* The bootstrap model is refitted on the original sample units, with a different seed for each replicate.
* The HCR of the bootstrap populations uses the poverty line of the estimates.
* `np_mse()` computes the MSE as the bootstrap variance of the estimates, with household weights rescaled for the number of times each household is resampled.

## Model selection

* `m_selection()` uses the fixed order procedure (`stepGAICAll.A()`) with `type = "A"` and the same terms for all the parameters (`stepGAICAll.B()`) with `type = "B"`, the default.

## Inequality indices

* `p_index()` and `sa_p_index()` accept the gamlss family names `"GA"` and `"PARETO1o"`.
* Closed-form Atkinson index of the GB2 distribution for any `epsilon`, and of the Pareto distribution for `epsilon = 1`.
* In `p_index()` `mu` is optional when it is not needed. With `index = "all"` the Atkinson index is `NA` for the distributions where it is not available.
* `sa_p_index()` and `np_mse()` use weights equal to 1 when `w = NULL`.

## Classes and methods

* Subclasses of `"saegamlss"`: `saegamlss_est`, `saegamlss_mse`, `saegamlss_index`, `saegamlss_index_mse`, `saegamlss_selection`, `saegamlss_pop`, `saegamlss_pindex` and `saegamlss_direct`.
* `print()` method.
* `xtable()` method, replacing `xtable_saegamlss()`.
* `as.data.frame()` includes the area column `sa`.
* `plot()` for simulated populations draws the histogram and the correlation matrix with ggplot2.
* `plot()` types `"ci"`, `"cv"` and `"est"` compare SAE-GAMLSS and direct estimates, with areas sorted by sample size.
* `export_saegamlss()` writes the results in csv, tsv, txt, rds, RData, tex, html, Stata, SPSS and SAS transport formats.

## Other changes

* Argument `verbose` with a progress bar; the output printed by gamlss is suppressed.
* Input checks with informative error messages in all exported functions.
* The functions do not change the state of the user's random number generator.
* The package imports only `dplyr`, `ggplot2`, `nlme` and `xtable`, besides `gamlss`.
* `direct_HT()` computes the Horvitz-Thompson estimator and its variance internally, matching areas and population sizes in the order of the sorted areas.
* The Gini index of the GB2 distribution is computed by numerical integration of the survival function.
* Vignette and test suite.

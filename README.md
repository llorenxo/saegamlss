# saegamlss

The **saegamlss** package provides a collection of functions for the estimation of unit-level Small Area Estimation (SAE) models within the Generalized Additive Models for Location, Scale and Shape (GAMLSS) framework. The package was originally developed for the article *Small Area Estimation of Household Economic Indicators under Unit-Level Generalized Additive Models for Location, Scale and Shape* by L. Mori and M.R. Ferrante, published in the Journal of Survey Statistics and Methodology (13(1), 160–196). It implements the complete workflow, ranging from the creation of artificial populations to model selection and the estimation of small area indicators together with their mean squared error, also for areas without sampled units. The estimation routines included in the package were also used in the study *Estimating the consumption-based carbon footprint: a small area model as a tool for place-based policies* by L. Mori and M.R. Ferrante, published in the Journal of the Royal Statistical Society: Series C (Applied Statistics), qlaf041. In addition, following *Small area estimation of economic inequality indices using GAMLSS in the absence of covariates* by L. Mori and M.R. Ferrante, published in the Journal of the Royal Statistical Society: Series A (Statistics in Society), qnaf141, the package includes functions for the estimation of the Gini, Atkinson and Theil indices through their closed-form expressions, together with their variability obtained through a nonparametric bootstrap procedure at the unit level, which is particularly useful in situations where covariates are not available. Results can be compared with direct estimates through dedicated plots and exported to the most common formats, including Stata, SPSS and SAS.

## Installation

```r
# install.packages("remotes")
remotes::install_github("llorenxo/saegamlss", build_vignettes = TRUE)
```

## Example

```r
library(saegamlss)

nonsample <- subset(pop_data, !(id %in% s_data$id))

est <- est_saegamlss(sample = s_data, nonsample = nonsample, y_dip = "y", sa = "sa",
                     f1 = y ~ x1 + random(sa), f2 = y ~ x2 + random(sa),
                     fdis = NO, Dis = rNO, R = 100, param = "both")

mse <- mse_saegamlss(est, loop = 100)
mse

dir <- direct_HT(y = "y", sa = "sa", pi = "pi", sample = s_data)
plot(mse, type = "ci", direct = dir)
```

A complete introduction is available in the vignette:

```r
vignette("Intro_to_saegamlss", package = "saegamlss")
```

## Citation

If you use **saegamlss**, please cite the articles above. The references are available with `citation("saegamlss")`.

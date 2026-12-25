# Real data: mice from a selection experiment

`ratones_morpho` ships with the package (Penna et al. 2017): 35 cranial
distances for 329 mice from five artificial selection lines, with sex,
age, generation and line. This vignette fits four of the distances, with
the relationship matrix built by
[`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
from the dam and sire recorded on each mouse, and then fits the same
model in size and shape coordinates.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`patchwork`](https://patchwork.data-imaginist.com)`)`

## Data

\
`dat`` ``<-`` ``ratones_morpho`\
[`table`](https://rdrr.io/r/base/table.html)`(``dat``$``selection``)`\
`#> `\
`#>   control downwards   upwards `\
`#>        67       121       141`

Four distances spanning the skull, on the log scale as usual for
morphometrics. The 35 distances are moderately integrated (one principal
component explains about 40% of the variance), so a handful of them
already carry a correlated genetic signal.

\
`traits`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"IS_PM"``, ``"NSL_NA"``, ``"PT_BA"``, ``"BA_OPI"``)`\
`dat``[``traits``]`` ``<-`` `[`log`](https://rdrr.io/r/base/Log.html)`(``dat``[``traits``]``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`cor`](https://rdrr.io/r/stats/cor.html)`(``dat``[``traits``]``)``, ``2``)`\
`#>        IS_PM NSL_NA PT_BA BA_OPI`\
`#> IS_PM   1.00  -0.04  0.61  -0.08`\
`#> NSL_NA -0.04   1.00  0.25   0.10`\
`#> PT_BA   0.61   0.25  1.00   0.04`\
`#> BA_OPI -0.08   0.10  0.04   1.00`

[`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
builds `Y`, `X` and `A` in one call. The formula gives the fixed
effects: sex, age at death and selection line (the lines differ in body
weight by construction, so their means must be modelled).
`pedigree = ped` adds the relationship matrix. The rows of
`ratones_morpho` are named with the individual IDs, so the pedigree is
matched to the rows of `Y` automatically, and parents without records
are added as founders.

\
`ped`` ``<-`` ``ratones_pedigree`\
`design`` ``<-`` `[`suppressWarnings`](https://rdrr.io/r/base/warning.html)`(`\
`  `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``IS_PM``, ``NSL_NA``, ``PT_BA``, ``BA_OPI``)`` ``~`` ``SEX`` ``+`` ``AGE`` ``+`` ``LIN``,`\
`                ``dat``, pedigree ``=`` ``ped``)``)`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``design``$``Y``)`\
`#> [1] 329   4`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``design``$``X``)`\
`#> [1] "(Intercept)" "SEXM"        "AGE"         "LINhp"       "LINs"       `\
`#> [6] "LINsp"       "LINt"`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``design``$``A``)`\
`#> [1] 329 329`

## Fit

\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design``$``Y``, ``design``$``X``, ``design``$``A``, lkj_prior ``=`` ``2``,`\
`                  iter ``=`` ``3000``, warmup ``=`` ``1500``, chains ``=`` ``4``, cores ``=`` ``4``,`\
`                  refresh ``=`` ``0``, seed ``=`` ``1``)`\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 3 finished in 30.0 seconds.`\
`#> Chain 2 finished in 35.7 seconds.`\
`#> Chain 1 finished in 35.9 seconds.`\
`#> Chain 4 finished in 53.5 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 38.8 seconds.`\
`#> Total execution time: 54.0 seconds.`\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"h2"``, ``"sigma_G"``, ``"sigma_E"``, ``"corrG"``)``)`\
`#> # A tibble: 28 × 10`\
`#>    variable    mean median      sd     mad     q5    q95  rhat ess_bulk ess_tail`\
`#>    <chr>      <dbl>  <dbl>   <dbl>   <dbl>  <dbl>  <dbl> <dbl>    <dbl>    <dbl>`\
`#>  1 h2[1]     0.263  0.255  0.100   0.0998  0.115  0.441   1.00    4078.    4159.`\
`#>  2 h2[2]     0.358  0.351  0.107   0.105   0.196  0.542   1.00    4422.    4316.`\
`#>  3 h2[3]     0.606  0.610  0.134   0.142   0.382  0.824   1.00    2669.    3281.`\
`#>  4 h2[4]     0.437  0.432  0.113   0.105   0.261  0.632   1.00    3988.    4263.`\
`#>  5 sigma_G[… 0.0220 0.0218 0.00483 0.00476 0.0144 0.0301  1.00    4054.    4156.`\
`#>  6 sigma_G[… 0.0221 0.0220 0.00397 0.00393 0.0160 0.0289  1.00    4366.    4924.`\
`#>  7 sigma_G[… 0.0237 0.0236 0.00352 0.00363 0.0179 0.0295  1.00    2664.    3262.`\
`#>  8 sigma_G[… 0.0229 0.0227 0.00366 0.00341 0.0171 0.0291  1.00    3616.    3301.`\
`#>  9 sigma_E[… 0.0372 0.0373 0.00245 0.00240 0.0331 0.0410  1.00    4910.    4015.`\
`#> 10 sigma_E[… 0.0298 0.0299 0.00231 0.00222 0.0258 0.0333  1.00    6021.    4719.`\
`#> # ℹ 18 more rows`\
`fit``$``diagnostic_summary``(``)`\
`#> $num_divergent`\
`#> [1] 0 0 0 0`\
`#> `\
`#> $num_max_treedepth`\
`#> [1] 0 0 0 0`\
`#> `\
`#> $ebfmi`\
`#> [1] 0.9077194 0.9510283 0.9000937 0.9239270`

The fixed effects, named after the columns of `X`:

\
`beta_draws`` ``<-`` `[`rename_beta`](https://diogro.github.io/stanimal/reference/rename_beta.md)`(``fit``, ``"beta"``)`\
`posterior``::`[`summarise_draws`](https://mc-stan.org/posterior/reference/draws_summary.html)`(``beta_draws``)`\
`#> # A tibble: 28 × 10`\
`#>    variable       mean   median      sd     mad       q5      q95  rhat ess_bulk`\
`#>    <chr>         <dbl>    <dbl>   <dbl>   <dbl>    <dbl>    <dbl> <dbl>    <dbl>`\
`#>  1 beta[1,(I…  1.42e+0  1.42e+0 1.49e-2 1.50e-2  1.40e+0  1.45e+0 1.00     3482.`\
`#>  2 beta[2,(I…  2.10e+0  2.10e+0 1.33e-2 1.33e-2  2.08e+0  2.12e+0 1.00     3495.`\
`#>  3 beta[3,(I…  2.36e+0  2.36e+0 1.12e-2 1.11e-2  2.34e+0  2.38e+0 1.00     2821.`\
`#>  4 beta[4,(I…  1.43e+0  1.43e+0 1.22e-2 1.23e-2  1.41e+0  1.45e+0 1.00     4146.`\
`#>  5 beta[1,SE… -3.91e-3 -3.85e-3 4.50e-3 4.51e-3 -1.14e-2  3.52e-3 1.00     5580.`\
`#>  6 beta[2,SE…  6.64e-3  6.65e-3 3.87e-3 3.88e-3  2.85e-4  1.31e-2 1.00     6121.`\
`#>  7 beta[3,SE…  2.53e-3  2.53e-3 2.90e-3 2.85e-3 -2.24e-3  7.36e-3 1.00     5192.`\
`#>  8 beta[4,SE… -6.33e-3 -6.31e-3 3.40e-3 3.42e-3 -1.19e-2 -7.85e-4 1.00     7925.`\
`#>  9 beta[1,AG…  5.14e-4  5.14e-4 8.38e-5 8.43e-5  3.78e-4  6.51e-4 1.000    6365.`\
`#> 10 beta[2,AG…  5.22e-4  5.22e-4 6.98e-5 7.04e-5  4.07e-4  6.36e-4 1.00     6826.`\
`#> # ℹ 18 more rows`\
`#> # ℹ 1 more variable: ess_tail <dbl>`

The traits are log distances, so variances are small numbers;
heritabilities and correlations are scale free and easier to read.

\
[`signif`](https://rdrr.io/r/base/Round.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"G"``)``, ``2``)`\
`#>           IS_PM   NSL_NA   PT_BA   BA_OPI`\
`#> IS_PM   0.00051  1.6e-04 3.0e-04 -1.1e-04`\
`#> NSL_NA  0.00016  5.1e-04 1.9e-04 -4.6e-05`\
`#> PT_BA   0.00030  1.9e-04 5.7e-04  2.2e-05`\
`#> BA_OPI -0.00011 -4.6e-05 2.2e-05  5.4e-04`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"corrG"``)``, ``2``)`\
`#>        IS_PM NSL_NA PT_BA BA_OPI`\
`#> IS_PM   1.00   0.30  0.56  -0.20`\
`#> NSL_NA  0.30   1.00  0.34  -0.09`\
`#> PT_BA   0.56   0.34  1.00   0.05`\
`#> BA_OPI -0.20  -0.09  0.05   1.00`

`P = G + E` is estimated after the fixed effects, so it is smaller than
the raw covariance of the traits, which also contains the sex, age and
line effects. It is close to the covariance of the least-squares
residuals:

\
[`signif`](https://rdrr.io/r/base/Round.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"P"``)``, ``2``)`\
`#>           IS_PM   NSL_NA    PT_BA   BA_OPI`\
`#> IS_PM   0.00190  5.3e-04  6.3e-04 -2.4e-04`\
`#> NSL_NA  0.00053  1.4e-03  4.0e-04 -3.8e-05`\
`#> PT_BA   0.00063  4.0e-04  9.3e-04 -6.6e-05`\
`#> BA_OPI -0.00024 -3.8e-05 -6.6e-05  1.2e-03`\
[`signif`](https://rdrr.io/r/base/Round.html)`(`[`cov`](https://rdrr.io/r/stats/cor.html)`(`[`residuals`](https://rdrr.io/r/stats/residuals.html)`(`[`lm`](https://rdrr.io/r/stats/lm.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``IS_PM``, ``NSL_NA``, ``PT_BA``, ``BA_OPI``)`` ``~`` ``SEX`` ``+`` ``AGE`` ``+`` ``LIN``,`\
`                        ``dat``)``)``)``, ``2``)`\
`#>           IS_PM   NSL_NA    PT_BA   BA_OPI`\
`#> IS_PM   0.00170  4.9e-04  0.00056 -2.1e-04`\
`#> NSL_NA  0.00049  1.3e-03  0.00037 -3.5e-05`\
`#> PT_BA   0.00056  3.7e-04  0.00080 -6.0e-05`\
`#> BA_OPI -0.00021 -3.5e-05 -0.00006  1.1e-03`

## Plots

Where the prior and the posterior overlap for h2 and `corrG`, the data
add little information.

\
[`plot_prior_posterior`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)`(``fit``, trait_names ``=`` ``traits``, ncol ``=`` ``4``)`

![plot of chunk prior-posterior](figures/ratones-prior-posterior-1.png)

plot of chunk prior-posterior

\
[`plot_forest`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)`(``fit``, trait_names ``=`` ``traits``)`

![plot of chunk forest](figures/ratones-forest-1.png)

plot of chunk forest

The residuals after the fixed effects, with posterior draws of the `G`
ellipses and the genetic correlations. `X = design$X` removes the sex,
age and line effects, so the cloud and the dashed ellipse have roughly
the covariance `P = G + E`.

\
[`plot_G_ellipses`](https://diogro.github.io/stanimal/reference/plot_G_ellipses.md)`(``fit``, ``design``$``Y``, trait_names ``=`` ``traits``, n_show ``=`` ``100``,`\
`                X ``=`` ``design``$``X``)`

![plot of chunk ellipses](figures/ratones-ellipses-1.png)

plot of chunk ellipses

\
[`plot_corr`](https://diogro.github.io/stanimal/reference/plot_corr.md)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"corrG"``)``, ``"Posterior mean corrG"``)`` ``+`\
`  `[`plot_corr`](https://diogro.github.io/stanimal/reference/plot_corr.md)`(`[`cor`](https://rdrr.io/r/stats/cor.html)`(``dat``[``traits``]``)``, ``"Observed P correlations"``)`

![plot of chunk corr](figures/ratones-corr-1.png)

plot of chunk corr

## The same model in size and shape coordinates

Size plus the three shape axes span the same space as the four traits,
so the likelihood is the same in another parametrisation: same number of
traits, same `X` and `A`. The priors differ. The fit to the scores sets
`prior_basis = "traits"`, which gives size and each shape axis its own
prior on the heritability and puts the LKJ prior on the correlations
between them. The default would pool the four heritabilities toward a
common value, and so shrink a difference between size and shape, and
would rotate the scores back to nearly the axes of the first fit.
`lkj_prior` stays at 2 in both.

\
`ss`` ``<-`` `[`size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md)`(``dat``[``traits``]``, n_shape ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``traits``)`` ``-`` ``1L``)`\
`dat_ss`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``dat``, ``ss``$``scores``)`\
`design_ss`` ``<-`` `[`suppressWarnings`](https://rdrr.io/r/base/warning.html)`(`\
`  `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``size``, ``shape1``, ``shape2``, ``shape3``)`` ``~`` ``SEX`` ``+`` ``AGE`` ``+`` ``LIN``,`\
`                ``dat_ss``, pedigree ``=`` ``ped``)``)`\
`fit_ss`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design_ss``$``Y``, ``design_ss``$``X``, ``design_ss``$``A``, lkj_prior ``=`` ``2``,`\
`                     prior_basis ``=`` ``"traits"``,`\
`                     iter ``=`` ``3000``, warmup ``=`` ``1500``, chains ``=`` ``4``, cores ``=`` ``4``,`\
`                     refresh ``=`` ``0``, seed ``=`` ``1``)`\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 4 finished in 37.1 seconds.`\
`#> Chain 3 finished in 44.8 seconds.`\
`#> Chain 1 finished in 50.5 seconds.`\
`#> Chain 2 finished in 69.8 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 50.5 seconds.`\
`#> Total execution time: 70.1 seconds.`

[`back_transform()`](https://diogro.github.io/stanimal/reference/back_transform.md)
maps every draw back to the measured traits, returning `G` as a traits
by traits by draws array named after the traits.

\
`post_ss`` ``<-`` `[`back_transform`](https://diogro.github.io/stanimal/reference/back_transform.md)`(``fit_ss``, ``ss``)`\
`G_traits`` ``<-`` `[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"G"``)`\
`G_size_shape`` ``<-`` `[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``post_ss``, ``"G"``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(``G_traits``, ``4``)`\
`#>         IS_PM NSL_NA PT_BA BA_OPI`\
`#> IS_PM   5e-04  2e-04 3e-04 -1e-04`\
`#> NSL_NA  2e-04  5e-04 2e-04  0e+00`\
`#> PT_BA   3e-04  2e-04 6e-04  0e+00`\
`#> BA_OPI -1e-04  0e+00 0e+00  5e-04`\
[`round`](https://rdrr.io/r/base/Round.html)`(``G_size_shape``, ``4``)`\
`#>         IS_PM NSL_NA PT_BA BA_OPI`\
`#> IS_PM   4e-04  3e-04 3e-04 -1e-04`\
`#> NSL_NA  3e-04  5e-04 2e-04  0e+00`\
`#> PT_BA   3e-04  2e-04 7e-04  1e-04`\
`#> BA_OPI -1e-04  0e+00 1e-04  6e-04`\
`# largest difference, relative to the largest element of G`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`max`](https://rdrr.io/r/base/Extremes.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``G_traits`` ``-`` ``G_size_shape``)``)`` ``/`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``G_traits``)``)``, ``3``)`\
`#> [1] 0.177`

The two fits are to linear maps of the same data, so
[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
can compare them on the trait scale once it is told the transformation:

\
`loo``::`[`loo_compare`](https://mc-stan.org/loo/reference/loo_compare.html)`(`[`list`](https://rdrr.io/r/base/list.html)`(``raw ``=`` `[`fit_loo`](https://diogro.github.io/stanimal/reference/fit_loo.md)`(``fit``)``,`\
`                      size_shape ``=`` `[`fit_loo`](https://diogro.github.io/stanimal/reference/fit_loo.md)`(``fit_ss``, transform ``=`` ``ss``)``)``)`\
`#>       model elpd_diff se_diff p_worse       diag_diff diag_elpd`\
`#>  size_shape       0.0     0.0      NA                          `\
`#>         raw      -0.6     1.7    0.63 |elpd_diff| < 4`\
`#> `\
`#> Diagnostic flags present.`\
`` #> See ?`loo-glossary` (sections `diag_diff` and `diag_elpd`) ``\
`#> or https://mc-stan.org/loo/reference/loo-glossary.html.`

The difference is well inside two standard errors, so the data do not
prefer one parametrisation: they are the same model under different
priors.

# Univariate animal model

For a single trait,
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
estimates the total standard deviation and the heritability, with a
half-normal prior on the first and a beta prior on h2 (`beta_prior`; the
default `c(1, 1)` is flat). The genetic and residual standard deviations
are reported as derived quantities.

This vignette simulates one trait on a random pedigree, fits it and
compares the posterior with the simulated truth.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`pedtools`](https://github.com/magnusdv/pedtools)`)``   ``# randomPed(); install with pak::pkg_install("cran/pedtools")`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`

## Simulation

A random pedigree of 1,500 individuals, a heritability of 0.6 and a sex
effect.

\
`ped`` ``<-`` `[`randomPed`](https://magnusdv.github.io/pedsuite/reference/randomPed.html)`(``1500``, ``50``, seed ``=`` ``2``)`\
`ped`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``id ``=`` ``ped``$``ID``, sire ``=`` ``ped``$``FIDX``, dam ``=`` ``ped``$``MIDX``)`\
`A`` ``<-`` `[`makeA`](https://diogro.github.io/stanimal/reference/makeA.md)`(``ped``)`\
`L_A`` ``<-`` `[`chol`](https://rdrr.io/r/base/chol.html)`(``A``)`\
`n`` ``<-`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``A``)`\
\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``41``)`\
`h2_true`` ``<-`` ``0.6`\
`G`` ``<-`` ``h2_true``          ``# additive genetic variance (P = 1)`\
`E`` ``<-`` ``1`` ``-`` ``h2_true``      ``# residual variance`\
\
`a`` ``<-`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``G``)`` ``*`` ``(`[`t`](https://rdrr.io/r/base/t.html)`(``L_A``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``)``)``   ``# Var(a) = G A`\
\
`beta`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``0.3``)``, ``2``, ``1``,`\
`               dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"Intercept"``, ``"sex"``)``, ``"trait"``)``)`\
`X`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``Intercept ``=`` ``1``, sex ``=`` `[`sample`](https://rdrr.io/r/base/sample.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``1``)``, ``n``, replace ``=`` ``TRUE``)``)`\
`e`` ``<-`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``, sd ``=`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``E``)``)`\
\
`Y`` ``<-`` ``X`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``beta`` ``+`` ``a`` ``+`` ``e`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``Y``)`` ``<-`` ``"trait"`\
\
`truth`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``h2 ``=`` ``h2_true``, sigma_G ``=`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``G``)``, sigma_E ``=`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``E``)``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(``truth``, ``3``)`\
`#>      h2 sigma_G sigma_E `\
`#>   0.600   0.775   0.632`

## Fitting the model

\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``, iter ``=`` ``3000``, warmup ``=`` ``2000``, chains ``=`` ``4``, cores ``=`` ``4``,`\
`                  refresh ``=`` ``0``, seed ``=`` ``1``)`\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 1 finished in 3.2 seconds.`\
`#> Chain 2 finished in 3.6 seconds.`\
`#> Chain 3 finished in 3.5 seconds.`\
`#> Chain 4 finished in 3.5 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 3.5 seconds.`\
`#> Total execution time: 4.1 seconds.`

The fit reports `h2`, `sigma_G` and `sigma_E` on the original scale,
plus the fixed effects.

\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"h2"``, ``"sigma_G"``, ``"sigma_E"``, ``"beta"``)``)`\
`#> # A tibble: 5 × 10`\
`#>   variable  mean median     sd    mad    q5   q95  rhat ess_bulk ess_tail`\
`#>   <chr>    <dbl>  <dbl>  <dbl>  <dbl> <dbl> <dbl> <dbl>    <dbl>    <dbl>`\
`#> 1 h2       0.684  0.685 0.0386 0.0384 0.620 0.747  1.00    1885.    2254.`\
`#> 2 sigma_G  0.857  0.857 0.0412 0.0410 0.790 0.926  1.00    1759.    1847.`\
`#> 3 sigma_E  0.581  0.581 0.0285 0.0280 0.534 0.627  1.00    2404.    2901.`\
`#> 4 beta[1]  1.09   1.09  0.133  0.132  0.873 1.32   1.00    2740.    2492.`\
`#> 5 beta[2]  0.342  0.342 0.0428 0.0430 0.272 0.412  1.00    3121.    2615.`

The fixed effects are named after the columns of `X`:

\
`beta_draws`` ``<-`` `[`rename_beta`](https://diogro.github.io/stanimal/reference/rename_beta.md)`(``fit``, ``"beta"``)`\
`posterior``::`[`summarise_draws`](https://mc-stan.org/posterior/reference/draws_summary.html)`(``beta_draws``)`\
`#> # A tibble: 2 × 10`\
`#>   variable         mean median     sd    mad    q5   q95  rhat ess_bulk ess_tail`\
`#>   <chr>           <dbl>  <dbl>  <dbl>  <dbl> <dbl> <dbl> <dbl>    <dbl>    <dbl>`\
`#> 1 beta[Intercept] 1.09   1.09  0.133  0.132  0.873 1.32   1.00    2740.    2492.`\
`#> 2 beta[sex]       0.342  0.342 0.0428 0.0430 0.272 0.412  1.00    3121.    2615.`

Posterior means against the simulated truth:

\
[`rbind`](https://rdrr.io/r/base/cbind.html)`(``estimate ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``h2 ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"h2"``)``)``,`\
`                   sigma_G ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"sigma_G"``)``)``,`\
`                   sigma_E ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"sigma_E"``)``)``)``,`\
`      truth ``=`` ``truth``)`\
`#>                 h2   sigma_G   sigma_E`\
`#> estimate 0.6840105 0.8571225 0.5808681`\
`#> truth    0.6000000 0.7745967 0.6324555`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`drop`](https://rdrr.io/r/base/drop.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"beta"``)``)``, ``3``)`\
`#> Intercept       sex `\
`#>     1.093     0.342`\
[`t`](https://rdrr.io/r/base/t.html)`(``beta``)`\
`#>       Intercept sex`\
`#> trait         1 0.3`

## Diagnostics

\
`fit``$``diagnostic_summary``(``quiet ``=`` ``TRUE``)``$``ebfmi`\
`#> [1] 0.9769259 0.9893814 1.0945556 0.9586090`\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"h2"``, ``"sigma_G"``, ``"sigma_E"``)``,`\
`            ``posterior``::`[`default_convergence_measures`](https://mc-stan.org/posterior/reference/draws_summary.html)`(``)``)`\
`#> # A tibble: 3 × 4`\
`#>   variable  rhat ess_bulk ess_tail`\
`#>   <chr>    <dbl>    <dbl>    <dbl>`\
`#> 1 h2        1.00    1885.    2254.`\
`#> 2 sigma_G   1.00    1759.    1847.`\
`#> 3 sigma_E   1.00    2404.    2901.`

\
`bayesplot``::`[`color_scheme_set`](https://mc-stan.org/bayesplot/reference/bayesplot-colors.html)`(``"blue"``)`\
`bayesplot``::`[`mcmc_trace`](https://mc-stan.org/bayesplot/reference/MCMC-traces.html)`(``fit``$``draws``(`[`c`](https://rdrr.io/r/base/c.html)`(``"sigma_G"``, ``"sigma_E"``, ``"h2"``)``)``)`

![plot of chunk trace](figures/univariate-trace-1.png)

plot of chunk trace

## Intervals against the truth

In
[`bayesplot::mcmc_recover_intervals()`](https://mc-stan.org/bayesplot/reference/MCMC-recover.html)
the filled circle is the posterior mean, the thick and thin segments are
the 80% and 99% intervals, and the simulated value is the hollow
triangle.

\
`pars`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"h2"``, ``"sigma_G"``, ``"sigma_E"``)`\
`bayesplot``::`[`mcmc_recover_intervals`](https://mc-stan.org/bayesplot/reference/MCMC-recover.html)`(`\
`  ``fit``$``draws``(``pars``)``, true ``=`` ``stats``::`[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``truth``, ``pars``)``,`\
`  prob ``=`` ``0.8``, prob_outer ``=`` ``0.99``, point_est ``=`` ``"mean"``)`

![plot of chunk intervals](figures/univariate-intervals-1.png)

plot of chunk intervals

## Prior against posterior

[`plot_prior_posterior()`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)
and
[`plot_forest()`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)
rebuild the prior the fit recorded, so the comparison is always against
the prior that was actually used.

\
[`plot_prior_posterior`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)`(``fit``, trait_names ``=`` ``"trait"``, ncol ``=`` ``3``)`

![plot of chunk
prior-posterior](figures/univariate-prior-posterior-1.png)

plot of chunk prior-posterior

\
[`plot_forest`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)`(``fit``, trait_names ``=`` ``"trait"``)`

![plot of chunk
prior-posterior](figures/univariate-prior-posterior-2.png)

plot of chunk prior-posterior

## An informative prior on h2

`beta_prior` sets the prior on the heritability. A Beta(5, 20) prior has
its mean at 0.2, well below the simulated 0.6. With 1,500 individuals
the data dominate and the two posteriors nearly agree:

\
`fit_informative`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``, beta_prior ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``5``, ``20``)``,`\
`                              iter ``=`` ``3000``, warmup ``=`` ``2000``, chains ``=`` ``4``,`\
`                              cores ``=`` ``4``, refresh ``=`` ``0``, seed ``=`` ``1``)`\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 2 finished in 3.0 seconds.`\
`#> Chain 1 finished in 3.3 seconds.`\
`#> Chain 3 finished in 3.7 seconds.`\
`#> Chain 4 finished in 3.6 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 3.4 seconds.`\
`#> Total execution time: 4.2 seconds.`

\
`draws_of`` ``<-`` ``function``(``fit``, ``label``)`\
`  `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``h2 ``=`` `[`as.vector`](https://rdrr.io/r/base/vector.html)`(``posterior``::`[`as_draws_matrix`](https://mc-stan.org/posterior/reference/draws_matrix.html)`(``fit``$``draws``(``"h2"``)``)``)``,`\
`             prior ``=`` ``label``)`\
`h2_draws`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(``draws_of``(``fit``, ``"Beta(1, 1)"``)``,`\
`                  ``draws_of``(``fit_informative``, ``"Beta(5, 20)"``)``)`\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``h2_draws``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``h2``, colour ``=`` ``prior``, fill ``=`` ``prior``)``)`` ``+`\
`  `[`geom_density`](https://ggplot2.tidyverse.org/reference/geom_density.html)`(``alpha ``=`` ``0.2``)`` ``+`\
`  `[`geom_vline`](https://ggplot2.tidyverse.org/reference/geom_abline.html)`(``xintercept ``=`` ``h2_true``, linetype ``=`` ``"dashed"``)`` ``+`\
`  `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``"h2"``, y ``=`` ``"Density"``,`\
`       title ``=`` ``"Posterior h2 under two priors (dashed = truth)"``)`` ``+`\
`  `[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`

![plot of chunk h2-densities](figures/univariate-h2-densities-1.png)

plot of chunk h2-densities

# Multivariate animal model

This vignette simulates five correlated traits on a random pedigree with
a known genetic covariance matrix `G`, fits the multivariate model with
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md),
and compares the posterior `G`, `E`, `P`, genetic correlations,
heritabilities and fixed effects with the simulated truth.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`pedtools`](https://github.com/magnusdv/pedtools)`)``   ``# randomPed(); install with pak::pkg_install("cran/pedtools")`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`patchwork`](https://patchwork.data-imaginist.com)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`

## Simulation

`random_covariance(method = "partial")` draws a random covariance matrix
(the package port of `evolqg::RandomMatrix(LKJ = FALSE)`). The residual
covariance is the identity.

\
`ped`` ``<-`` `[`randomPed`](https://magnusdv.github.io/pedsuite/reference/randomPed.html)`(``1500``, ``50``, seed ``=`` ``2``)`\
`ped`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``id ``=`` ``ped``$``ID``, sire ``=`` ``ped``$``FIDX``, dam ``=`` ``ped``$``MIDX``)`\
`A`` ``<-`` `[`makeA`](https://diogro.github.io/stanimal/reference/makeA.md)`(``ped``)`\
`L_A`` ``<-`` `[`chol`](https://rdrr.io/r/base/chol.html)`(``A``)`\
\
`n_traits`` ``<-`` ``5`\
`traits`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"trait"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_traits``)``)`\
\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``41``)`\
`(``G`` ``<-`` `[`random_covariance`](https://diogro.github.io/stanimal/reference/random_covariance.md)`(``n_traits``, method ``=`` ``"partial"``, trait_names ``=`` ``traits``)``)`\
`#>            trait1      trait2     trait3     trait4     trait5`\
`#> trait1  1.0000000  0.43528119 -0.3527655 0.65838924 -0.5730190`\
`#> trait2  0.4352812  1.00000000 -0.5595610 0.09106039 -0.7158400`\
`#> trait3 -0.3527655 -0.55956098  1.0000000 0.42988339  0.9424567`\
`#> trait4  0.6583892  0.09106039  0.4298834 1.00000000  0.1563740`\
`#> trait5 -0.5730190 -0.71584004  0.9424567 0.15637400  1.0000000`\
`E`` ``<-`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``n_traits``)`\
\
`n`` ``<-`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``A``)`\
`a`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(``L_A``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``n_traits``)``, ``n``, ``n_traits``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``G``)`\
\
`beta`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``1``, ``n_traits``)``,`\
`                 `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n_traits``, ``0``, ``1``)``,`\
`                 `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n_traits``, ``1``, ``1``)``)``, ``3``, ``n_traits``, byrow ``=`` ``TRUE``,`\
`               dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"Intercept"``, ``"sex"``, ``"Z"``)``, ``traits``)``)`\
`X`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``Intercept ``=`` ``1``, sex ``=`` `[`sample`](https://rdrr.io/r/base/sample.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``1``)``, ``n``, replace ``=`` ``TRUE``)``,`\
`           Z ``=`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``)``)`\
`e`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``n_traits``)``, ``n``, ``n_traits``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``E``)`\
\
`Y`` ``<-`` ``X`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``beta`` ``+`` ``a`` ``+`` ``e`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``Y``)`` ``<-`` ``traits`

## Fit

\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``, lkj_prior ``=`` ``2``,`\
`                  iter ``=`` ``3000``, warmup ``=`` ``2000``, chains ``=`` ``4``, cores ``=`` ``4``,`\
`                  refresh ``=`` ``0``, seed ``=`` ``1``)`\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 3 finished in 156.7 seconds.`\
`#> Chain 1 finished in 172.8 seconds.`\
`#> Chain 2 finished in 184.7 seconds.`\
`#> Chain 4 finished in 191.6 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 176.4 seconds.`\
`#> Total execution time: 192.5 seconds.`

By default the scale and LKJ priors of the unstructured model act on the
principal axes of the residual phenotypic covariance and not on the
traits themselves, so they shrink `G` toward the shape of `P` instead of
toward uncorrelated traits (`prior_basis`, see
[`?lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)).
The likelihood and every reported quantity are those of the traits.

The fit is a `CmdStanMCMC` object: summaries and diagnostics use its
methods, and the draws work with `posterior` and `bayesplot`.

\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"h2"``, ``"corrG"``)``)`\
`#> # A tibble: 30 × 10`\
`#>    variable     mean median     sd    mad     q5    q95   rhat ess_bulk ess_tail`\
`#>    <chr>       <dbl>  <dbl>  <dbl>  <dbl>  <dbl>  <dbl>  <dbl>    <dbl>    <dbl>`\
`#>  1 h2[1]       0.455  0.454 0.0421 0.0413  0.386  0.524  1.000    4353.    3763.`\
`#>  2 h2[2]       0.459  0.459 0.0406 0.0411  0.392  0.525  1.00     4165.    3526.`\
`#>  3 h2[3]       0.461  0.460 0.0413 0.0407  0.393  0.529  1.00     3357.    3523.`\
`#>  4 h2[4]       0.463  0.463 0.0421 0.0419  0.393  0.532  1.00     3559.    3547.`\
`#>  5 h2[5]       0.507  0.507 0.0384 0.0393  0.444  0.570  1.00     4471.    3533.`\
`#>  6 corrG[1,1]  1      1     0      0       1      1     NA          NA       NA `\
`#>  7 corrG[2,1]  0.479  0.482 0.0731 0.0735  0.354  0.593  1.00     3776.    3143.`\
`#>  8 corrG[3,1] -0.351 -0.354 0.0750 0.0760 -0.472 -0.227  1.000    3810.    3885.`\
`#>  9 corrG[4,1]  0.604  0.606 0.0625 0.0633  0.497  0.703  1.00     3870.    3544.`\
`#> 10 corrG[5,1] -0.553 -0.556 0.0641 0.0640 -0.655 -0.443  1.00     3030.    2946.`\
`#> # ℹ 20 more rows`\
`fit``$``diagnostic_summary``(``)`\
`#> $num_divergent`\
`#> [1] 0 0 0 0`\
`#> `\
`#> $num_max_treedepth`\
`#> [1] 0 0 0 0`\
`#> `\
`#> $ebfmi`\
`#> [1] 0.9876559 1.0333716 0.9413500 0.9892666`

[`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md)
returns every quantity as an array with the traits first and the draws
last, with named dimensions.

\
`draws`` ``<-`` `[`fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.md)`(``fit``)`\
`draws`\
`#> <fit_draws> 4000 draws, 5 trait(s)`\
`#> traits: trait1, trait2, trait3, trait4, trait5 `\
`#>   G        5 x 5 x 4000`\
`#>   E        5 x 5 x 4000`\
`#>   P        5 x 5 x 4000`\
`#>   corrG    5 x 5 x 4000`\
`#>   corrE    5 x 5 x 4000`\
`#>   corrP    5 x 5 x 4000`\
`#>   h2       5 x 4000`\
`#>   sigma_G  5 x 4000`\
`#>   sigma_E  5 x 4000`\
`#>   sigma_P  5 x 4000`\
`#>   beta     5 x 3 x 4000`\
`#>   s_G      5 x 4000`

## Posterior means against the truth

[`draws_mean()`](https://diogro.github.io/stanimal/reference/draws_mean.md)
and
[`draws_quantile()`](https://diogro.github.io/stanimal/reference/draws_mean.md)
give matrices back. Residual correlations are not a model output;
[`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md)
derives them from the `E` draws.

\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"G"``)``, ``2``)``; `[`round`](https://rdrr.io/r/base/Round.html)`(``G``, ``2``)`\
`#>        trait1 trait2 trait3 trait4 trait5`\
`#> trait1   0.85   0.42  -0.31   0.52  -0.50`\
`#> trait2   0.42   0.93  -0.50   0.14  -0.67`\
`#> trait3  -0.31  -0.50   0.92   0.39   0.86`\
`#> trait4   0.52   0.14   0.39   0.87   0.14`\
`#> trait5  -0.50  -0.67   0.86   0.14   0.99`\
`#>        trait1 trait2 trait3 trait4 trait5`\
`#> trait1   1.00   0.44  -0.35   0.66  -0.57`\
`#> trait2   0.44   1.00  -0.56   0.09  -0.72`\
`#> trait3  -0.35  -0.56   1.00   0.43   0.94`\
`#> trait4   0.66   0.09   0.43   1.00   0.16`\
`#> trait5  -0.57  -0.72   0.94   0.16   1.00`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"E"``)``, ``2``)`\
`#>        trait1 trait2 trait3 trait4 trait5`\
`#> trait1   1.01   0.06  -0.06   0.05  -0.03`\
`#> trait2   0.06   1.09  -0.06   0.02  -0.05`\
`#> trait3  -0.06  -0.06   1.07   0.00   0.02`\
`#> trait4   0.05   0.02   0.00   1.01   0.01`\
`#> trait5  -0.03  -0.05   0.02   0.01   0.96`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"corrP"``)``, ``2``)``; `[`round`](https://rdrr.io/r/base/Round.html)`(`[`cov2cor`](https://rdrr.io/r/stats/cor.html)`(``G`` ``+`` ``E``)``, ``2``)`\
`#>        trait1 trait2 trait3 trait4 trait5`\
`#> trait1   1.00   0.25  -0.19   0.30  -0.28`\
`#> trait2   0.25   1.00  -0.28   0.08  -0.36`\
`#> trait3  -0.19  -0.28   1.00   0.20   0.45`\
`#> trait4   0.30   0.08   0.20   1.00   0.08`\
`#> trait5  -0.28  -0.36   0.45   0.08   1.00`\
`#>        trait1 trait2 trait3 trait4 trait5`\
`#> trait1   1.00   0.22  -0.18   0.33  -0.29`\
`#> trait2   0.22   1.00  -0.28   0.05  -0.36`\
`#> trait3  -0.18  -0.28   1.00   0.21   0.47`\
`#> trait4   0.33   0.05   0.21   1.00   0.08`\
`#> trait5  -0.29  -0.36   0.47   0.08   1.00`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`draws_quantile`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"corrE"``, probs ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.05``, ``0.95``)``)``, ``2``)`\
`#> , , 5%`\
`#> `\
`#>        trait1 trait2 trait3 trait4 trait5`\
`#> trait1   1.00  -0.02  -0.14  -0.03  -0.10`\
`#> trait2  -0.02   1.00  -0.13  -0.06  -0.12`\
`#> trait3  -0.14  -0.13   1.00  -0.08  -0.06`\
`#> trait4  -0.03  -0.06  -0.08   1.00  -0.07`\
`#> trait5  -0.10  -0.12  -0.06  -0.07   1.00`\
`#> `\
`#> , , 95%`\
`#> `\
`#>        trait1 trait2 trait3 trait4 trait5`\
`#> trait1   1.00   0.13   0.02   0.13   0.05`\
`#> trait2   0.13   1.00   0.02   0.10   0.03`\
`#> trait3   0.02   0.02   1.00   0.07   0.10`\
`#> trait4   0.13   0.10   0.07   1.00   0.08`\
`#> trait5   0.05   0.03   0.10   0.08   1.00`

The fixed effects, with rows as traits:

\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"beta"``)``, ``2``)`\
`#>        Intercept   sex     Z`\
`#> trait1      0.87  0.31  2.17`\
`#> trait2      1.03 -0.29 -0.43`\
`#> trait3      1.05 -1.57 -0.90`\
`#> trait4      0.96  0.74  2.31`\
`#> trait5      1.06 -0.32 -0.22`\
[`t`](https://rdrr.io/r/base/t.html)`(``beta``)`\
`#>        Intercept        sex          Z`\
`#> trait1         1  0.3019750  2.1913930`\
`#> trait2         1 -0.2768797 -0.4746209`\
`#> trait3         1 -1.5898600 -0.8988280`\
`#> trait4         1  0.7823274  2.3449193`\
`#> trait5         1 -0.2121282 -0.1703294`

## Intervals against the truth

In these plots the filled circle is the posterior mean, the thick and
thin segments are the 80% and 99% intervals, and the simulated value is
the hollow triangle.

\
`bayesplot``::`[`color_scheme_set`](https://mc-stan.org/bayesplot/reference/bayesplot-colors.html)`(``"blue"``)`\
`interval_plot`` ``<-`` ``function``(``pars``, ``truth``)`` ``{`\
`  ``bayesplot``::`[`mcmc_recover_intervals`](https://mc-stan.org/bayesplot/reference/MCMC-recover.html)`(`\
`    ``fit``$``draws``(``pars``)``, true ``=`` ``stats``::`[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``truth``, ``pars``)``,`\
`    prob ``=`` ``0.8``, prob_outer ``=`` ``0.99``, point_est ``=`` ``"mean"``)`\
`}`\
`pairs`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(`[`lower.tri`](https://rdrr.io/r/base/lower.tri.html)`(`[`diag`](https://rdrr.io/r/base/diag.html)`(``n_traits``)``)``, arr.ind ``=`` ``TRUE``)`\
`interval_plot``(`[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"h2[%d]"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_traits``)``)``,`\
`              `[`diag`](https://rdrr.io/r/base/diag.html)`(``G``)`` ``/`` ``(`[`diag`](https://rdrr.io/r/base/diag.html)`(``G``)`` ``+`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``E``)``)``)`

![plot of chunk intervals](figures/multivariate-intervals-1.png)

plot of chunk intervals

\
`interval_plot``(`[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"corrG[%d,%d]"``, ``pairs``[``, ``1``]``, ``pairs``[``, ``2``]``)``,`\
`              `[`cov2cor`](https://rdrr.io/r/stats/cor.html)`(``G``)``[``pairs``]``)`

![plot of chunk intervals](figures/multivariate-intervals-2.png)

plot of chunk intervals

## Prior against posterior

Where the prior and the posterior overlap, the data add little
information. The prior shown is the one the fit used, drawn on the
rotated basis and mapped to the traits, so it is centered on the
phenotypic correlations and not on zero.

\
[`plot_prior_posterior`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)`(``fit``, trait_names ``=`` ``traits``, ncol ``=`` ``3``)`

![plot of chunk
prior-posterior](figures/multivariate-prior-posterior-1.png)

plot of chunk prior-posterior

## Genetic ellipses and correlations

[`plot_G_ellipses()`](https://diogro.github.io/stanimal/reference/plot_G_ellipses.md)
shows the residuals after the fixed effects with posterior draws of the
`G` ellipses, and the genetic correlations.

\
[`plot_G_ellipses`](https://diogro.github.io/stanimal/reference/plot_G_ellipses.md)`(``fit``, ``Y``, n_show ``=`` ``100``, X ``=`` ``X``)`

![plot of chunk ellipses](figures/multivariate-ellipses-1.png)

plot of chunk ellipses

\
[`plot_corr`](https://diogro.github.io/stanimal/reference/plot_corr.md)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"corrG"``)``, ``"Estimated"``)`` ``+`\
`  `[`plot_corr`](https://diogro.github.io/stanimal/reference/plot_corr.md)`(`[`cov2cor`](https://rdrr.io/r/stats/cor.html)`(``G``)``, ``"True"``)`

![plot of chunk corr](figures/multivariate-corr-1.png)

plot of chunk corr

## A derived quantity: eigenvalue variance

Any function of `G` has a posterior: apply it to every draw. Here, the
relative variance of the eigenvalues of `G`, a common measure of
integration.

\
`eig_var`` ``<-`` `[`apply`](https://rdrr.io/r/base/apply.html)`(``draws``$``G``, ``3``, ``evolqg``::`[`CalcEigenVar`](https://rdrr.io/pkg/evolqg/man/CalcEigenVar.html)`)`\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``value ``=`` ``eig_var``)``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``value``)``)`` ``+`\
`  `[`geom_density`](https://ggplot2.tidyverse.org/reference/geom_density.html)`(``fill ``=`` ``"grey70"``, colour ``=`` ``NA``)`` ``+`\
`  `[`geom_vline`](https://ggplot2.tidyverse.org/reference/geom_abline.html)`(``xintercept ``=`` ``evolqg``::`[`CalcEigenVar`](https://rdrr.io/pkg/evolqg/man/CalcEigenVar.html)`(``G``)``,`\
`             colour ``=`` ``"red"``, linetype ``=`` ``"dashed"``)`` ``+`\
`  `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``"Eigenvalue variance of G"``, y ``=`` ``"Density"``,`\
`       title ``=`` ``"Posterior eigenvalue variance of G (dashed = true value)"``)`` ``+`\
`  `[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`

![plot of chunk eigenvar](figures/multivariate-eigenvar-1.png)

plot of chunk eigenvar

# Comparing covariance structures

[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
offers five multivariate covariance structures:

1.  unstructured `G`, unstructured `E` (the default);
2.  unstructured `G`, diagonal `E`;
3.  factor `G`, unstructured `E`;
4.  factor `G`, diagonal `E`;
5.  factor `G`, shared-factor `E`: the same latent factors drive `G` and
    `E`.

This vignette simulates five traits from a two-factor `G` and a diagonal
`E` (so model 4 is the true one) and fits all five. It scores each fit
twice: by its error against the simulated truth, which only a simulation
can give, and by held-out predictive density with
[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md),
which is the question a user can ask of real data.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`

## Simulation

The first factor loads on traits 1 to 3, the second on traits 3 to 5.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1234``)`\
`n_traits`` ``<-`` ``5L`\
`n_factors`` ``<-`` ``2L`\
`traits`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"t"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_traits``)``)`\
\
`Lambda`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``0.90``,  ``0.00``,`\
`                   ``0.85``,  ``0.00``,`\
`                   ``0.70``,  ``0.30``,`\
`                   ``0.00``,  ``0.80``,`\
`                   ``0.00``, ``-``0.70``)``, ``n_traits``, ``n_factors``, byrow ``=`` ``TRUE``)`\
`Psi`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.35``, ``0.40``, ``0.30``, ``0.45``, ``0.50``)`\
`G`` ``<-`` ``Lambda`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`t`](https://rdrr.io/r/base/t.html)`(``Lambda``)`` ``+`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``Psi``)`\
`E`` ``<-`` `[`diag`](https://rdrr.io/r/base/diag.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``0.80``, ``0.90``, ``0.75``, ``0.85``, ``0.95``)``)`\
[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``G``)`` ``<-`` `[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``E``)`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``traits``, ``traits``)`\
\
`n_gen`` ``<-`` ``5``; ``n_breed`` ``<-`` ``100`\
`ped`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``id ``=`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_gen`` ``*`` ``n_breed``)``,`\
`                  sire ``=`` ``NA_integer_``, dam ``=`` ``NA_integer_``,`\
`                  sex ``=`` ``NA_character_``)`\
`ped``$``sex``[`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_breed``)``]`` ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"M"``, ``"F"``)``, each ``=`` ``n_breed`` ``/`` ``2``)``)`\
`for`` ``(``g`` ``in`` ``2``:``n_gen``)`` ``{`\
`  ``kids`` ``<-`` ``(``(``g`` ``-`` ``1``)`` ``*`` ``n_breed`` ``+`` ``1``)``:``(``g`` ``*`` ``n_breed``)`\
`  ``pool`` ``<-`` ``ped``[``ped``$``id`` ``<`` `[`min`](https://rdrr.io/r/base/Extremes.html)`(``kids``)``, ``]`\
`  ``ped``$``sire``[``kids``]`` ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(``pool``$``id``[``pool``$``sex`` ``==`` ``"M"``]``, ``n_breed``, ``TRUE``)`\
`  ``ped``$``dam``[``kids``]``  ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(``pool``$``id``[``pool``$``sex`` ``==`` ``"F"``]``, ``n_breed``, ``TRUE``)`\
`  ``ped``$``sex``[``kids``]``  ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"M"``, ``"F"``)``, ``n_breed``, ``TRUE``)`\
`}`\
`A`` ``<-`` `[`makeA`](https://diogro.github.io/stanimal/reference/makeA.md)`(``ped``)`\
\
`n`` ``<-`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``A``)`\
`X`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``Intercept ``=`` ``1``, sex ``=`` `[`rbinom`](https://rdrr.io/r/stats/Binomial.html)`(``n``, ``1``, ``0.5``)``,`\
`           age ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``, ``3``, ``0.5``)``, ``2``)``)`\
`B`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``10``, ``n_traits``)``, `[`rep`](https://rdrr.io/r/base/rep.html)`(``1.5``, ``n_traits``)``, `[`rep`](https://rdrr.io/r/base/rep.html)`(``0.4``, ``n_traits``)``)`\
`Y`` ``<-`` ``X`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``B`` ``+`\
`  `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(``A``)``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``n_traits``)``, ``n``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``G``)`` ``+`\
`  `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``n_traits``)``, ``n``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``E``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``Y``)`` ``<-`` ``traits`

## Fitting the five structures

Every fit uses the same chain settings, the unstructured parts the same
LKJ shape and the factor parts the same horseshoe, so differences
reflect the structure. The fit with unstructured `G` and `E` has its
priors on the default rotated basis (`prior_basis`), and every other
structure has them on the traits. `A` is decomposed once and passed to
every fit as `eigen_A`.

\
`e`` ``<-`` `[`eigen`](https://rdrr.io/r/base/eigen.html)`(``A``, symmetric ``=`` ``TRUE``)`\
`eigen_A`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``Q ``=`` ``e``$``vectors``, lambda ``=`` ``e``$``values``)`\
\
`fit_one`` ``<-`` ``function``(``...``)`` ``{`\
`  ``elapsed`` ``<-`` `[`system.time`](https://rdrr.io/r/base/system.time.html)`(`\
`    ``fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``, eigen_A ``=`` ``eigen_A``,`\
`                      iter ``=`` ``2000``, warmup ``=`` ``1000``, chains ``=`` ``4``, cores ``=`` ``4``,`\
`                      refresh ``=`` ``0``, seed ``=`` ``1``, ``...``)``)``[[``"elapsed"``]``]`\
`  `[`attr`](https://rdrr.io/r/base/attr.html)`(``fit``, ``"elapsed"``)`` ``<-`` ``elapsed`\
`  ``fit`\
`}`\
`factor_args`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``genetic_structure ``=`` ``"factor"``, n_factors ``=`` ``n_factors``,`\
`                    hs_global_scale ``=`` ``2``, hs_slab_scale ``=`` ``2``)`\
\
`fits`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  ``"G us, E us"``         ``=`` ``fit_one``(``)``,`\
`  ``"G us, E diag"``       ``=`` ``fit_one``(``residual_structure ``=`` ``"diagonal"``)``,`\
`  ``"G factor, E us"``     ``=`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``fit_one``, ``factor_args``)``,`\
`  ``"G factor, E diag"``   ``=`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``fit_one``, `[`c`](https://rdrr.io/r/base/c.html)`(``factor_args``,`\
`                                            residual_structure ``=`` ``"diagonal"``)``)``,`\
`  ``"G factor, E shared"`` ``=`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``fit_one``, `[`c`](https://rdrr.io/r/base/c.html)`(``factor_args``,`\
`                                            residual_structure ``=`` ``"shared_factor"``)``)`\
`)`\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 4 finished in 26.0 seconds.`\
`#> Chain 3 finished in 30.9 seconds.`\
`#> Chain 2 finished in 32.4 seconds.`\
`#> Chain 1 finished in 35.0 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 31.1 seconds.`\
`#> Total execution time: 35.3 seconds.`\
`#> `\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 4 finished in 16.4 seconds.`\
`#> Chain 3 finished in 16.7 seconds.`\
`#> Chain 1 finished in 17.2 seconds.`\
`#> Chain 2 finished in 22.7 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 18.2 seconds.`\
`#> Total execution time: 22.9 seconds.`\
`#> `\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 2 finished in 38.5 seconds.`\
`#> Chain 1 finished in 38.7 seconds.`\
`#> Chain 3 finished in 39.0 seconds.`\
`#> Chain 4 finished in 40.7 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 39.2 seconds.`\
`#> Total execution time: 41.0 seconds.`\
`#> `\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 1 finished in 35.7 seconds.`\
`#> Chain 3 finished in 36.0 seconds.`\
`#> Chain 4 finished in 37.5 seconds.`\
`#> Chain 2 finished in 38.2 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 36.8 seconds.`\
`#> Total execution time: 38.3 seconds.`\
`#> `\
`#> Running MCMC with 4 parallel chains...`\
`#> Chain 1 finished in 141.3 seconds.`\
`#> Chain 2 finished in 141.8 seconds.`\
`#> Chain 4 finished in 144.5 seconds.`\
`#> Chain 3 finished in 172.7 seconds.`\
`#> `\
`#> All 4 chains finished successfully.`\
`#> Mean chain execution time: 150.1 seconds.`\
`#> Total execution time: 172.9 seconds.`

## Against the truth

Relative MSE divides each elementwise mean squared error by the mean
squared truth, so errors on quantities with different scales can be
compared. The correlation comparison uses the upper triangle, since the
diagonal is always 1. `min_ess` is the smallest bulk effective sample
size across the unique elements of `G`.

\
`relative_mse`` ``<-`` ``function``(``estimate``, ``truth``)`\
`  `[`mean`](https://rdrr.io/r/base/mean.html)`(``(``estimate`` ``-`` ``truth``)``^``2``)`` ``/`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``truth``^``2``)`\
`upper`` ``<-`` ``function``(``S``)`` `[`cov2cor`](https://rdrr.io/r/stats/cor.html)`(``S``)``[`[`upper.tri`](https://rdrr.io/r/base/lower.tri.html)`(``S``)``]`\
\
`score`` ``<-`` ``function``(``fit``)`` ``{`\
`  ``G_hat`` ``<-`` `[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"G"``)`\
`  ``E_hat`` ``<-`` `[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"E"``)`\
`  ``G_draws`` ``<-`` `[`fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.md)`(``fit``)``$``G`\
`  ``keep`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(`[`lower.tri`](https://rdrr.io/r/base/lower.tri.html)`(``G``)``, arr.ind ``=`` ``TRUE``)`\
`  ``keep`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(``keep``, `[`cbind`](https://rdrr.io/r/base/cbind.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_traits``)``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_traits``)``)``)`\
`  ``ess`` ``<-`` `[`apply`](https://rdrr.io/r/base/apply.html)`(``keep``, ``1``, ``function``(``ij``)`\
`    ``posterior``::`[`ess_bulk`](https://mc-stan.org/posterior/reference/ess_bulk.html)`(``G_draws``[``ij``[``1``]``, ``ij``[``2``]``, ``]``)``)`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``G ``=`` ``relative_mse``(``G_hat``, ``G``)``,`\
`    E ``=`` ``relative_mse``(``E_hat``, ``E``)``,`\
`    h2 ``=`` ``relative_mse``(`[`diag`](https://rdrr.io/r/base/diag.html)`(``G_hat``)`` ``/`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``G_hat`` ``+`` ``E_hat``)``,`\
`                      `[`diag`](https://rdrr.io/r/base/diag.html)`(``G``)`` ``/`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``G`` ``+`` ``E``)``)``,`\
`    corrG ``=`` ``relative_mse``(``upper``(``G_hat``)``, ``upper``(``G``)``)``,`\
`    min_ess ``=`` `[`min`](https://rdrr.io/r/base/Extremes.html)`(``ess``)``,`\
`    divergences ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``fit``$``diagnostic_summary``(``quiet ``=`` ``TRUE``)``$``num_divergent``)``,`\
`    time_s ``=`` `[`attr`](https://rdrr.io/r/base/attr.html)`(``fit``, ``"elapsed"``)``)`\
`}`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``fits``, ``score``)``)``, ``3``)`\
`#>                        G     E    h2 corrG  min_ess divergences  time_s`\
`#> G us, E us         0.039 0.033 0.007 0.073 2887.912           0  37.264`\
`#> G us, E diag       0.028 0.010 0.005 0.051 3753.115           0  24.489`\
`#> G factor, E us     0.044 0.039 0.010 0.075 1891.844           0  42.624`\
`#> G factor, E diag   0.028 0.010 0.006 0.050 2854.336           0  39.957`\
`#> G factor, E shared 0.026 0.019 0.006 0.049 2672.758           0 174.791`

## Held-out predictive density

[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
leaves out one individual at a time. Relatives share breeding values, so
the term for an animal is the density of its traits given every other
animal, computed after the fit from the draws (non-factorized LOO).
Every fit is to the same response, so the constant the standardization
contributes cancels in the comparison.

\
`loos`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``fits``, ``fit_loo``, eigen_A ``=`` ``eigen_A``)`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(``loos``, ``function``(``l``)`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``l``$``diagnostics``$``pareto_k`` ``>`` ``0.7``)``)`\
`#>         G us, E us       G us, E diag     G factor, E us   G factor, E diag `\
`#>                  0                  0                  0                  0 `\
`#> G factor, E shared `\
`#>                  0`\
`loo``::`[`loo_compare`](https://mc-stan.org/loo/reference/loo_compare.html)`(``loos``)`\
`#>               model elpd_diff se_diff p_worse       diag_diff diag_elpd`\
`#>    G factor, E diag       0.0     0.0      NA                          `\
`#>        G us, E diag      -0.5     0.9    0.70 |elpd_diff| < 4          `\
`#>  G factor, E shared      -3.8     1.5    0.99 |elpd_diff| < 4          `\
`#>      G factor, E us     -10.2     3.2    1.00                          `\
`#>          G us, E us     -11.9     3.0    1.00`\
`#> `\
`#> Diagnostic flags present.`\
`` #> See ?`loo-glossary` (sections `diag_diff` and `diag_elpd`) ``\
`#> or https://mc-stan.org/loo/reference/loo-glossary.html.`

Every model is compared with the best one: `elpd_diff` is its loss
relative to that model and `se_diff` the standard error of the
difference. A difference smaller than about twice its standard error is
not an ordering.

Here the ranking separates the residual structure clearly. Both
unstructured-`E` models lose more than three standard errors against the
best fit, so the data prefer a diagonal `E`, which is what generated
them. The shared-factor model sits between the two: it forces the
factors that drive `G` to drive `E` too, which a diagonal `E` does not
have. The genetic structure is not separated: with a diagonal `E`, the
factor and unstructured `G` are about one standard error apart. That
matches the table against the truth, where those two fits have nearly
the same error. With five traits a factor `G` saves few parameters; its
advantage, in accuracy and in sampling time, grows with the number of
traits, where an unstructured `G` becomes expensive.

Timings are single runs of the
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
call. The shared-factor model is the slowest to sample.

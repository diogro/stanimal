# Laplace approximation

[`lmm_animal_laplace()`](https://diogro.github.io/stanimal/reference/laplace.md)
and
[`lm_phen_cov_laplace()`](https://diogro.github.io/stanimal/reference/laplace.md)
fit the same models as the samplers by a Laplace approximation: a
Gaussian at the mode on the unconstrained scale, with draws from it
transformed to the reported quantities. It is not a posterior sample.
There are no MCMC diagnostics, and the draw-based tools
([`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md),
[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md),
[`breeding_values()`](https://diogro.github.io/stanimal/reference/breeding_values.md),
[`posterior_predictive()`](https://diogro.github.io/stanimal/reference/posterior_predictive.md),
[`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md))
refuse the result. Use it to explore, then confirm with the sampler.

This vignette compares the two on the same simulated phenotypic data.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``2026``)`\
`n`` ``<-`` ``200`\
`X`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``intercept ``=`` ``1``, predictor ``=`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``)``)`\
`P`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``0.4``, ``0.4``, ``1.5``)``, ``2``)`\
`Y`` ``<-`` ``X`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``-``0.5``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``0.3``, ``-``0.2``)``)`` ``+`\
`  `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``2``)``, ``n``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``P``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``Y``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"trait1"``, ``"trait2"``)`

\
`approx`` ``<-`` `[`lm_phen_cov_laplace`](https://diogro.github.io/stanimal/reference/laplace.md)`(``Y``, ``X``, draws ``=`` ``2000``, seed ``=`` ``41``)`\
`#> Initial log joint probability = -14269.4 `\
`#> Exception: lkj_corr_cholesky_lpdf: Random variable[2] is 0, but must be positive! (in '/tmp/RtmpF0CVwp/model-17ebba7f01bae8.stan', line 170, column 2 to column 43) `\
`#> Optimization terminated normally:  `\
`#>   Convergence detected: relative gradient magnitude is below tolerance `\
`#> Finished in  0.1 seconds.`\
`sampled`` ``<-`` `[`lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)`(``Y``, ``X``, iter ``=`` ``1000``, warmup ``=`` ``500``, chains ``=`` ``2``,`\
`                       cores ``=`` ``2``, seed ``=`` ``41``, refresh ``=`` ``0``)`\
`#> Running MCMC with 2 parallel chains...`\
`#> Chain 1 finished in 0.2 seconds.`\
`#> Chain 2 finished in 0.2 seconds.`\
`#> `\
`#> Both chains finished successfully.`\
`#> Mean chain execution time: 0.2 seconds.`\
`#> Total execution time: 0.3 seconds.`

\
`approx`\
`#> Laplace approximation, not a posterior sample`\
`#>   model : lm_phen_cov_laplace `\
`#>   draws :2000 (seed 41)`\
`#>   time  : 0.8 s`\
`#> `\
`#> No MCMC convergence diagnostics exist for this object, and the draw-based`\
`#> functions refuse it. Standard deviations for variances and`\
`#> heritabilities are the least reliable entries.`\
`#> `\
`#>              quantity  mean       sd`\
`#>      P[trait1,trait1] 0.946 9.59e-02`\
`#>      P[trait2,trait1] 0.348 8.94e-02`\
`#>      P[trait1,trait2] 0.348 8.94e-02`\
`#>      P[trait2,trait2] 1.619 1.56e-01`\
`#>  corrP[trait1,trait1] 1.000 0.00e+00`\
`#>  corrP[trait2,trait1] 0.280 6.44e-02`\
`#>  corrP[trait1,trait2] 0.280 6.44e-02`\
`#>  corrP[trait2,trait2] 1.000 9.33e-17`\
`#>       sigma_P[trait1] 0.971 4.91e-02`\
`#>       sigma_P[trait2] 1.271 6.13e-02`\
`sampled``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"P"``, ``"corrP"``)``)``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"variable"``, ``"mean"``, ``"sd"``, ``"rhat"``)``]`\
`#> # A tibble: 8 × 4`\
`#>   variable    mean     sd  rhat`\
`#>   <chr>      <dbl>  <dbl> <dbl>`\
`#> 1 P[1,1]     0.964 0.0947  1.00`\
`#> 2 P[2,1]     0.362 0.0954  1.00`\
`#> 3 P[1,2]     0.362 0.0954  1.00`\
`#> 4 P[2,2]     1.66  0.174   1.00`\
`#> 5 corrP[1,1] 1     0      NA   `\
`#> 6 corrP[2,1] 0.286 0.0665  1.00`\
`#> 7 corrP[1,2] 0.286 0.0665  1.00`\
`#> 8 corrP[2,2] 1     0      NA`\
`sampled``$``diagnostic_summary``(``)`\
`#> $num_divergent`\
`#> [1] 0 0`\
`#> `\
`#> $num_max_treedepth`\
`#> [1] 0 0`\
`#> `\
`#> $ebfmi`\
`#> [1] 1.027234 1.100035`

Agreement here does not guarantee agreement in other models. Skewed or
multimodal posteriors are approximated poorly, particularly for
variances and heritabilities, whose standard deviations are the least
reliable entries of the approximation.

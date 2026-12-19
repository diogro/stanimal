# Univariate animal model

For a single trait,
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
estimates the total standard deviation and the heritability, with a
half-normal prior on the first and a beta prior on h2 (`beta_prior`; the
default `c(1, 1)` is flat). The genetic and residual standard deviations
are reported as derived quantities.

This vignette simulates one trait on a random pedigree, fits it and
compares the posterior with the simulated truth.

``` r

library(stanimal)
library(pedtools)   # randomPed(); install with pak::pkg_install("cran/pedtools")
library(ggplot2)
```

## Simulation

A random pedigree of 1,500 individuals, a heritability of 0.6 and a sex
effect.

``` r

ped <- randomPed(1500, 50, seed = 2)
ped <- data.frame(id = ped$ID, sire = ped$FIDX, dam = ped$MIDX)
A <- makeA(ped)
L_A <- chol(A)
n <- nrow(A)

set.seed(41)
h2_true <- 0.6
G <- h2_true          # additive genetic variance (P = 1)
E <- 1 - h2_true      # residual variance

a <- sqrt(G) * (t(L_A) %*% rnorm(n))   # Var(a) = G A

beta <- matrix(c(1, 0.3), 2, 1,
               dimnames = list(c("Intercept", "sex"), "trait"))
X <- cbind(Intercept = 1, sex = sample(c(0, 1), n, replace = TRUE))
e <- rnorm(n, sd = sqrt(E))

Y <- X %*% beta + a + e
colnames(Y) <- "trait"

truth <- c(h2 = h2_true, sigma_G = sqrt(G), sigma_E = sqrt(E))
round(truth, 3)
#>      h2 sigma_G sigma_E 
#>   0.600   0.775   0.632
```

## Fitting the model

``` r

fit <- lmm_animal(Y, X, A, iter = 3000, warmup = 2000, chains = 4, cores = 4,
                  refresh = 0, seed = 1)
#> Running MCMC with 4 parallel chains...
#> Chain 1 finished in 3.2 seconds.
#> Chain 2 finished in 3.6 seconds.
#> Chain 3 finished in 3.5 seconds.
#> Chain 4 finished in 3.5 seconds.
#> 
#> All 4 chains finished successfully.
#> Mean chain execution time: 3.5 seconds.
#> Total execution time: 4.1 seconds.
```

The fit reports `h2`, `sigma_G` and `sigma_E` on the original scale,
plus the fixed effects.

``` r

fit$summary(c("h2", "sigma_G", "sigma_E", "beta"))
#> # A tibble: 5 × 10
#>   variable  mean median     sd    mad    q5   q95  rhat ess_bulk ess_tail
#>   <chr>    <dbl>  <dbl>  <dbl>  <dbl> <dbl> <dbl> <dbl>    <dbl>    <dbl>
#> 1 h2       0.684  0.685 0.0386 0.0384 0.620 0.747  1.00    1885.    2254.
#> 2 sigma_G  0.857  0.857 0.0412 0.0410 0.790 0.926  1.00    1759.    1847.
#> 3 sigma_E  0.581  0.581 0.0285 0.0280 0.534 0.627  1.00    2404.    2901.
#> 4 beta[1]  1.09   1.09  0.133  0.132  0.873 1.32   1.00    2740.    2492.
#> 5 beta[2]  0.342  0.342 0.0428 0.0430 0.272 0.412  1.00    3121.    2615.
```

The fixed effects are named after the columns of `X`:

``` r

beta_draws <- rename_beta(fit, "beta")
posterior::summarise_draws(beta_draws)
#> # A tibble: 2 × 10
#>   variable         mean median     sd    mad    q5   q95  rhat ess_bulk ess_tail
#>   <chr>           <dbl>  <dbl>  <dbl>  <dbl> <dbl> <dbl> <dbl>    <dbl>    <dbl>
#> 1 beta[Intercept] 1.09   1.09  0.133  0.132  0.873 1.32   1.00    2740.    2492.
#> 2 beta[sex]       0.342  0.342 0.0428 0.0430 0.272 0.412  1.00    3121.    2615.
```

Posterior means against the simulated truth:

``` r

rbind(estimate = c(h2 = unname(draws_mean(fit, "h2")),
                   sigma_G = unname(draws_mean(fit, "sigma_G")),
                   sigma_E = unname(draws_mean(fit, "sigma_E"))),
      truth = truth)
#>                 h2   sigma_G   sigma_E
#> estimate 0.6840105 0.8571225 0.5808681
#> truth    0.6000000 0.7745967 0.6324555
round(drop(draws_mean(fit, "beta")), 3)
#> Intercept       sex 
#>     1.093     0.342
t(beta)
#>       Intercept sex
#> trait         1 0.3
```

## Diagnostics

``` r

fit$diagnostic_summary(quiet = TRUE)$ebfmi
#> [1] 0.9769259 0.9893814 1.0945556 0.9586090
fit$summary(c("h2", "sigma_G", "sigma_E"),
            posterior::default_convergence_measures())
#> # A tibble: 3 × 4
#>   variable  rhat ess_bulk ess_tail
#>   <chr>    <dbl>    <dbl>    <dbl>
#> 1 h2        1.00    1885.    2254.
#> 2 sigma_G   1.00    1759.    1847.
#> 3 sigma_E   1.00    2404.    2901.
```

``` r

bayesplot::color_scheme_set("blue")
bayesplot::mcmc_trace(fit$draws(c("sigma_G", "sigma_E", "h2")))
```

![plot of chunk trace](figures/univariate-trace-1.png)

plot of chunk trace

## Intervals against the truth

In
[`bayesplot::mcmc_recover_intervals()`](https://mc-stan.org/bayesplot/reference/MCMC-recover.html)
the filled circle is the posterior mean, the thick and thin segments are
the 80% and 99% intervals, and the simulated value is the hollow
triangle.

``` r

pars <- c("h2", "sigma_G", "sigma_E")
bayesplot::mcmc_recover_intervals(
  fit$draws(pars), true = stats::setNames(truth, pars),
  prob = 0.8, prob_outer = 0.99, point_est = "mean")
```

![plot of chunk intervals](figures/univariate-intervals-1.png)

plot of chunk intervals

## Prior against posterior

[`plot_prior_posterior()`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)
and
[`plot_forest()`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)
rebuild the prior the fit recorded, so the comparison is always against
the prior that was actually used.

``` r

plot_prior_posterior(fit, trait_names = "trait", ncol = 3)
```

![plot of chunk
prior-posterior](figures/univariate-prior-posterior-1.png)

plot of chunk prior-posterior

``` r

plot_forest(fit, trait_names = "trait")
```

![plot of chunk
prior-posterior](figures/univariate-prior-posterior-2.png)

plot of chunk prior-posterior

## An informative prior on h2

`beta_prior` sets the prior on the heritability. A Beta(5, 20) prior has
its mean at 0.2, well below the simulated 0.6. With 1,500 individuals
the data dominate and the two posteriors nearly agree:

``` r

fit_informative <- lmm_animal(Y, X, A, beta_prior = c(5, 20),
                              iter = 3000, warmup = 2000, chains = 4,
                              cores = 4, refresh = 0, seed = 1)
#> Running MCMC with 4 parallel chains...
#> Chain 2 finished in 3.0 seconds.
#> Chain 1 finished in 3.3 seconds.
#> Chain 3 finished in 3.7 seconds.
#> Chain 4 finished in 3.6 seconds.
#> 
#> All 4 chains finished successfully.
#> Mean chain execution time: 3.4 seconds.
#> Total execution time: 4.2 seconds.
```

``` r

draws_of <- function(fit, label)
  data.frame(h2 = as.vector(posterior::as_draws_matrix(fit$draws("h2"))),
             prior = label)
h2_draws <- rbind(draws_of(fit, "Beta(1, 1)"),
                  draws_of(fit_informative, "Beta(5, 20)"))
ggplot(h2_draws, aes(h2, colour = prior, fill = prior)) +
  geom_density(alpha = 0.2) +
  geom_vline(xintercept = h2_true, linetype = "dashed") +
  labs(x = "h2", y = "Density",
       title = "Posterior h2 under two priors (dashed = truth)") +
  theme_minimal()
```

![plot of chunk h2-densities](figures/univariate-h2-densities-1.png)

plot of chunk h2-densities

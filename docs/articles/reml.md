# REML

[`lmm_animal_reml()`](https://diogro.github.io/stanimal/reference/lmm_animal_reml.md)
fits the animal model by restricted maximum likelihood (REML), with the
compiled solver of the [indri](https://diogro.github.io/indri/) package.
The model is that of
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
with unstructured `G` and `E`, without the priors. It returns point
estimates instead of a posterior, takes a fraction of a second for a few
traits, and does not need CmdStan. Use it to compare a Bayesian fit with
a REML analysis of the same data, or for a first look at them.

``` r

library(stanimal)
```

## Simulation

Families of full sibs give a relationship matrix without any pedigree
code.

``` r

set.seed(1)
G <- matrix(c(0.60, 0.30, 0.10,
              0.30, 0.50, 0.20,
              0.10, 0.20, 0.40), 3)
E <- matrix(c(0.80, 0.20, 0.00,
              0.20, 0.70, 0.10,
              0.00, 0.10, 0.60), 3)
dimnames(G) <- dimnames(E) <- rep(list(c("wing", "tail", "beak")), 2)

simulate_families <- function(n_fam, size) {
  n <- n_fam * size
  A <- kronecker(diag(n_fam), matrix(0.5, size, size) + diag(0.5, size))
  X <- cbind(Intercept = 1, sex = rbinom(n, 1, 0.5))
  B <- cbind(wing = c(1, 0.5), tail = c(-1, -0.2), beak = c(0, 0.3))
  Y <- X %*% B +
    t(chol(A)) %*% matrix(rnorm(n * 3), n) %*% chol(G) +
    matrix(rnorm(n * 3), n) %*% chol(E)
  list(Y = Y, X = X, A = A, B = B)
}
sim <- simulate_families(n_fam = 100, size = 5)
```

## Fit

``` r

fit <- lmm_animal_reml(sim$Y, sim$X, sim$A)
fit
#> REML animal model: 3 trait(s), converged in 2 iterations
#> Restricted log-likelihood: -2236.576 
#> 
#> G:
#>       wing  tail  beak
#> wing 0.804 0.221 0.156
#> tail 0.221 0.473 0.162
#> beak 0.156 0.162 0.304
#> 
#> E:
#>        wing  tail   beak
#> wing  0.854 0.401 -0.053
#> tail  0.401 0.779  0.138
#> beak -0.053 0.138  0.836
#> 
#> h2:
#>  wing  tail  beak 
#> 0.485 0.378 0.266
```

The result is a list of matrices on the scale of `Y`. `G_se` holds
approximate standard errors, from the inverse of the average information
matrix.

``` r

round(G, 2)                 # simulated
#>      wing tail beak
#> wing  0.6  0.3  0.1
#> tail  0.3  0.5  0.2
#> beak  0.1  0.2  0.4
round(fit$G, 2)             # estimated
#>      wing tail beak
#> wing 0.80 0.22 0.16
#> tail 0.22 0.47 0.16
#> beak 0.16 0.16 0.30
round(fit$G_se, 2)
#>      wing tail beak
#> wing 0.19 0.12 0.10
#> tail 0.12 0.13 0.09
#> beak 0.10 0.09 0.10
round(fit$corrG, 2)
#>      wing tail beak
#> wing 1.00 0.36 0.32
#> tail 0.36 1.00 0.43
#> beak 0.32 0.43 1.00
round(fit$beta, 2); t(sim$B)
#>      Intercept   sex
#> wing      0.94  0.33
#> tail     -1.02 -0.25
#> beak      0.07  0.22
#>      [,1] [,2]
#> wing    1  0.5
#> tail   -1 -0.2
#> beak    0  0.3
```

There are no draws, so
[`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md)
and the other functions that need them refuse the fit.
`plot_corr(fit$corrG)` works, because it takes a matrix.

## Missing records

Missing values go in as `NA`. Every observed record is used, and the
likelihood is exactly that of the observed records.

``` r

Y_gaps <- sim$Y
Y_gaps[sample(length(Y_gaps), 150)] <- NA
fit_gaps <- lmm_animal_reml(Y_gaps, sim$X, sim$A)
round(fit_gaps$G, 2)
#>      wing tail beak
#> wing 0.77 0.12 0.13
#> tail 0.12 0.42 0.12
#> beak 0.13 0.12 0.37
```

## Breeding values

[`breeding_values()`](https://diogro.github.io/stanimal/reference/breeding_values.md)
predicts the additive genetic value of each individual, as a deviation
from the fixed effects. For a REML fit these are the usual BLUPs. The
standard errors are square roots of prediction error variances, which
include the uncertainty of the fixed effects but not that of `G` and
`E`. An individual with missing records is predicted from its other
traits and its relatives.

``` r

ebv <- breeding_values(fit_gaps)
ebv
#> <stanimal_breeding_values> 500 individual(s), 3 trait(s), BLUP
#> G and E at their REML estimates, beta by GLS; reliability is 1 - PEV / (A_nn G_kk)
#>  individual trait  value    se reliability
#>           1  wing  0.160 0.568       0.583
#>           2  wing  0.456 0.568       0.583
#>           3  wing -0.117 0.567       0.584
#>           4  wing  0.322 0.734       0.302
#>           1  tail -0.387 0.481       0.456
#>           2  tail -0.749 0.481       0.456
#>           3  tail -0.827 0.481       0.456
#>           4  tail -0.584 0.484       0.448
#>           1  beak  0.181 0.456       0.430
#>           2  beak  0.278 0.456       0.430
#>           3  beak  0.172 0.456       0.430
#>           4  beak  0.414 0.460       0.421
```

## Many fits on one relationship matrix

Nearly all the time of a small fit goes into the eigendecomposition of
`A`. Compute it once when fitting several sets of traits on the same
individuals.

``` r

e <- eigen(sim$A, symmetric = TRUE)
eigen_A <- list(Q = e$vectors, lambda = e$values)
fit_pair <- lmm_animal_reml(sim$Y[, 1:2], sim$X, sim$A, eigen_A = eigen_A)
c(all = fit$elapsed, with_eigen_A = fit_pair$elapsed)
#>          all with_eigen_A 
#>        0.114        0.008
```

## Small samples

REML keeps `G` positive semidefinite but does nothing else to regularize
it. With few individuals the estimate can be singular: a genetic
variance of zero, or a genetic correlation of -1 or 1. Here the wing and
tail are simulated 200 times with 100 individuals, at a true genetic
correlation of 0.55.

``` r

small <- vapply(1:200, function(i) {
  s <- simulate_families(n_fam = 20, size = 5)
  f <- lmm_animal_reml(s$Y[, 1:2], s$X, s$A)
  c(rG = f$corrG[1, 2], converged = f$converged)
}, numeric(2))
rG <- small["rG", ]
c(converged = mean(small["converged", ]),
  zero_variance = mean(is.na(rG)),
  at_plus_or_minus_1 = mean(abs(rG) > 0.999, na.rm = TRUE))
#>          converged      zero_variance at_plus_or_minus_1 
#>               1.00               0.00               0.13
```

``` r

hist(rG, breaks = seq(-1.0001, 1.0001, length.out = 41), col = "#2e5878",
     border = "white", main = NULL, xlab = "REML genetic correlation")
abline(v = cov2cor(G)[1, 2], lwd = 2, lty = 2)
```

![plot of chunk small-plot](figures/reml-small-plot-1.png)

plot of chunk small-plot

The dashed line is the simulated correlation. Every fit converged, so
the estimates at 1 or -1 are maxima of the restricted likelihood, not
failures of the optimizer. The standard errors are not reliable there.
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
reports the uncertainty of such a correlation as a posterior, and its
priors keep the estimate off the boundary.

## Other REML programs

`examples/trait_comparison.R` fits one simulated data set, five traits
in 500 individuals of a five-generation pedigree, with several programs.
Times are from a single run with one BLAS thread. Relative errors are
mean squared errors divided by the mean squared true value.

| Program | Time (s) | Error of `G` | Error of `E` | Error of `h2` |
|----|----|----|----|----|
| [`lmm_animal_reml()`](https://diogro.github.io/stanimal/reference/lmm_animal_reml.md) | 0.1 | 0.1414 | 0.0709 | 0.0195 |
| ASReml-R | 0.7 | 0.1414 | 0.0709 | 0.0195 |
| sommer | 1.4 | 0.1415 | 0.0709 | 0.0195 |
| lme4breeding | 13.5 | 0.0988 | 0.1212 | 0.0420 |
| [`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md), sampled | 31.5 | 0.1018 | 0.0538 | 0.0158 |

The first three programs find the same estimates, and lme4breeding ends
at different ones. One data set says which programs agree and roughly
how long they take, not which is the more accurate.

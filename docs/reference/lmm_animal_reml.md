# Fit an animal model by REML

Estimates the genetic and residual covariance matrices of a univariate
or multivariate animal model by restricted maximum likelihood, with the
compiled solver of the indri package. It has no priors and returns point
estimates, usually in well under a second for a few traits. Use it to
compare
[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
with a REML analysis of the same model, or for a quick first look at the
data.

## Usage

``` r
lmm_animal_reml(Y, X = NULL, A, eigen_A = NULL, max_iter = 200)
```

## Arguments

- Y:

  Numeric response vector or matrix, with individuals in rows. `NA`
  marks a missing record; every observed record is used.

- X:

  Optional numeric full-column-rank fixed-effects design matrix, with
  the same rows as `Y`. The default `NULL` fits an intercept-only model.
  It needs no column representing a constant.

- A:

  Symmetric positive-semidefinite relationship matrix, matched to `Y` as
  in
  [`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md).

- eigen_A:

  Optional eigendecomposition of `A`, as in
  [`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md).
  The decomposition is most of the cost of a fit with few traits, so
  supply it when fitting many models on the same `A`.

- max_iter:

  Largest number of iterations of the optimizer, a whole number.

## Value

An object of class `stanimal_reml`, a list with

- `G`, `E`, `P` the genetic, residual and phenotypic (`G + E`)
  covariance matrices, on the scale of `Y`.

- `corrG` the genetic correlations, `NA` for a trait whose genetic
  variance is estimated as zero.

- `h2` the heritability of each trait.

- `beta` the generalized least squares estimates of the fixed effects at
  the estimated covariances, trait by term.

- `G_se` the approximate standard errors of the entries of `G`, and
  `G_vcov` the sampling covariance of its lower triangle, taken row by
  row. Both come from the inverse average information, and are `NULL`
  when that matrix is singular.

- `loglik` the maximized restricted log-likelihood.

- `converged`, `iterations` whether the optimizer certified the maximum,
  and how many steps it took.

- `elapsed` seconds the fit took, with the decomposition of `A`.

- `call` the matched call.

[`breeding_values`](https://diogro.github.io/stanimal/reference/breeding_values.md)
predicts the breeding values from it. There are no draws, so
[`fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.md)
and the other functions that read a posterior refuse it.

## Details

The model is the one of
[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
with unstructured `G` and `E`, without its priors. Both matrices are
kept positive semidefinite, so with weak data the estimate of `G` can be
singular, with genetic correlations at or near -1 and 1 or variances of
zero. The standard errors rely on large samples and are not reliable
there.

Every missing record adds a column to the equations the solver
factorizes, so gaps cost time: with five traits in 500 individuals, 1000
missing records out of 2500 took the fit from 0.01 to 1.4 seconds. Two
traits never observed in the same individual are refused, since their
residual covariance is not identified.

Restricted log-likelihoods can be compared only between fits with the
same `Y` and `X`. Programs differ in the constants they drop from it.

## See also

[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md),
[`lmm_animal_gibbs`](https://diogro.github.io/stanimal/reference/lmm_animal_gibbs.md),
[`breeding_values`](https://diogro.github.io/stanimal/reference/breeding_values.md)

## Examples

``` r
set.seed(1)
A <- kronecker(diag(40), matrix(0.5, 5, 5) + diag(0.5, 5))
G <- matrix(c(1, 0.5, 0.5, 1), 2)
Y <- t(chol(A)) %*% matrix(rnorm(400), 200) %*% chol(G) +
  matrix(rnorm(400), 200)
colnames(Y) <- c("wing", "tail")
fit <- lmm_animal_reml(Y, A = A)
fit
#> REML animal model: 2 trait(s), converged in 2 iterations
#> Restricted log-likelihood: -706.5378 
#> 
#> G:
#>       wing  tail
#> wing 0.875 0.436
#> tail 0.436 0.781
#> 
#> E:
#>        wing   tail
#> wing  1.216 -0.033
#> tail -0.033  1.419
#> 
#> h2:
#>  wing  tail 
#> 0.418 0.355 
fit$G_se
#>           wing      tail
#> wing 0.3556539 0.2625773
#> tail 0.2625773 0.3501762
breeding_values(fit)
#> <stanimal_breeding_values> 200 individual(s), 2 trait(s), BLUP
#> G and E at their REML estimates, beta by GLS; reliability is 1 - PEV / (A_nn G_kk)
#>  individual trait  value    se reliability
#>           1  wing  0.128 0.639       0.533
#>           2  wing  0.755 0.639       0.533
#>           3  wing -0.183 0.639       0.533
#>           4  wing  0.306 0.639       0.533
#>           1  tail  0.319 0.631       0.490
#>           2  tail  1.108 0.631       0.490
#>           3  tail  0.527 0.631       0.490
#>           4  tail  0.709 0.631       0.490
```

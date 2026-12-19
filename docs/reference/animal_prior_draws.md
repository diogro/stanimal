# Prior draws for heritabilities and genetic correlations

Samples the priors that
[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
places on the genetic and residual covariance matrices and summarises
them as heritabilities and genetic correlations, which do not depend on
the scale of the data.

## Usage

``` r
animal_prior_draws(
  n_traits,
  n = 4000,
  lkj_prior = 2,
  trait_names = NULL,
  beta_prior = c(1, 1),
  correlation_prior = c("lkj", "size", "shared_size"),
  prior_basis = NULL
)
```

## Arguments

- n_traits:

  Number of traits, a whole number of at least 1.

- n:

  Number of prior draws, a whole number of at least 1.

- lkj_prior:

  LKJ shape used in the fit, a finite number above 0. Shapes below 1 put
  mass on correlations near +/-1, and a shape of 0 or less is not a
  distribution.

- trait_names:

  Optional trait names.

- beta_prior:

  Shapes of the beta prior on the heritability of each trait, as in
  [`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md).

- correlation_prior:

  Prior on the genetic correlations, as in
  [`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md):
  `"lkj"` (default), or `"size"` and `"shared_size"`, which draw each
  correlation matrix as \\D(ll^T + R)D\\ with \\R \sim\\
  LKJ(`lkj_prior`), size loadings \\l_k = \mu + \sigma z_k\\,
  \\\mu^2/(1+\mu^2) \sim\\ Beta(1, 1), \\\sigma \sim\\ half-normal(0, 1)
  and \\z_k \sim N(0, 1)\\. The two size priors differ only in how `E`
  shares the loading pattern, so they give the same draws here. They
  need at least two traits.

- prior_basis:

  `NULL` (default) for priors on the traits, or the `K` by `K` matrix
  \\T\\ of a rotated basis, as returned in `attr(fit, "prior_basis")` by
  [`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md).
  The draws are then those of the rotated model: pooled axis
  heritabilities, half-normal(0, 1) phenotypic scales and LKJ
  correlations on the axes, with \\G = T G_b T^T\\ and \\E = T E_b
  T^T\\. Needs `correlation_prior = "lkj"`. The prior on the traits then
  depends on the data through \\T\\.

## Value

A long data frame with columns `type` (`"Heritability"` or
`"Genetic correlation"`), `parameter` and `value`.

## Details

Heritabilities are Beta(`beta_prior`) and correlation matrices are
LKJ(`lkj_prior`), as in the Stan models. This is the prior on the
traits. The default unstructured fit of `lmm_animal` places its priors
on a rotated basis, and its prior is drawn by passing that basis as
`prior_basis`.

The residual correlation structure of the fit does not enter these
draws: heritability divides the genetic variance by the phenotypic
variance, which only uses the diagonal of the residual covariance, and
the genetic correlations come from the correlation matrix of `G`. So
`residual_structure` makes no difference here, and there is no argument
for it.

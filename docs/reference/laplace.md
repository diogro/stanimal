# Laplace approximations of the covariance fits

Fits the same model as
[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
or
[`lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
and returns a Gaussian approximation at the posterior mode instead of
posterior draws. It can be much faster than sampling, but has no MCMC
diagnostics: there is no `Rhat`, divergence count or effective sample
size, because there are no chains.

## Usage

``` r
lmm_animal_laplace(
  Y,
  X = NULL,
  A,
  lkj_prior = 2,
  beta_prior = c(1, 1),
  blend_A = FALSE,
  model_file = NULL,
  residual_structure = c("unstructured", "diagonal", "shared_factor"),
  genetic_structure = c("unstructured", "factor"),
  n_factors = NULL,
  hs_global_scale = 1,
  hs_slab_scale = 1,
  column_decay = 0.8,
  draws = 2000,
  seed = NULL,
  correlation_prior = c("lkj", "size"),
  prior_basis = "phenotypic",
  ...
)

lm_phen_cov_laplace(
  Y,
  X = NULL,
  lkj_prior = 2,
  covariance_structure = c("unstructured", "factor"),
  n_factors = NULL,
  hs_global_scale = 1,
  hs_slab_scale = 1,
  column_decay = 0.8,
  model_file = NULL,
  draws = 2000,
  seed = NULL,
  ...
)
```

## Arguments

- Y, X, A:

  Relationship matrix and data, as in
  [`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md).
  `lmm_animal_laplace()` needs `A`; `lm_phen_cov_laplace()` does not
  take one.

- lkj_prior:

  Positive shape parameter of the LKJ prior. `1` is uniform over
  correlation matrices, not over each pairwise correlation: their
  marginal distribution concentrates increasingly around zero as
  dimension increases. Larger shapes add shrinkage toward zero. For
  multivariate models it applies to unstructured `G`, including with
  diagonal `E`, and to unstructured `E`, including with factor `G`. It
  is unused for factor `G` with diagonal `E`, shared-factor and
  univariate models; explicitly supplying it there warns.

- beta_prior:

  Parameters of the beta prior on h2. Used by the univariate model, the
  unstructured multivariate model and the ordinary factor model for the
  trait heritabilities, and by the shared-factor model for the factor
  heritabilities. The default `c(1, 1)` is flat on h2 and on each factor
  heritability. With a rotated `prior_basis`, the default of the
  unstructured multivariate model, it is the prior on the common
  heritability that the basis axes are pooled toward.

- blend_A:

  If TRUE, replace A with 0.99 \* A + 0.01 \* I before fitting. Optional
  regularization that makes a singular A strictly positive definite (for
  example for a custom `model_file` that declares `cov_matrix[N] A`).

- model_file:

  Optional path to a custom Stan file replacing the default model.

- residual_structure:

  Residual covariance for multivariate fits: "unstructured" (default,
  full covariance between traits), "diagonal", or "shared_factor". With
  a diagonal residual, environmental covariances between traits are
  absorbed into the genetic covariance and inflate heritability, so
  "unstructured" is recommended when estimating G without a factor
  model. "shared_factor" requires `genetic_structure = "factor"` and
  fits the shared-factor model \\G = \Lambda
  \mathrm{diag}(h^2\_\text{factor}) \Lambda^T + \Psi_G\\, \\E = \Lambda
  \mathrm{diag}(1 - h^2\_\text{factor}) \Lambda^T + \Psi_E\\, so the
  same latent factors explain genetic and residual covariance and each
  factor has a heritability.

- genetic_structure:

  Genetic covariance for multivariate fits: "unstructured" (default,
  direct scales and LKJ correlation) or "factor", which uses the sparse
  factor model \\G = \mathrm{diag}(s_G)(\Lambda\Lambda^T +
  \Psi)\mathrm{diag}(s_G)\\ on the correlation scale. The factor model
  gives loadings regularized-horseshoe priors for automatic shrinkage;
  loadings are not exactly zero. The ordinary factor model reports
  `loadings`, `factor_magnitude`, `uniqueness`, `communality` and `s_G`.
  With `residual_structure = "shared_factor"` the same loadings also
  structure E, and the fit reports `loadings`, `factor_magnitude`,
  `factor_heritability`, `genetic_uniqueness`, `residual_uniqueness`,
  `uniqueness` and `communality`. It is available only for multivariate
  fits and is not compatible with `model_file`.

- n_factors:

  Number of factors when `genetic_structure = "factor"`; for
  `residual_structure = "shared_factor"` these are shared by `G` and
  `E`. It is a whole number between 1 and the number of traits minus
  one. If `NULL`, the factor model falls back to
  `min(K - 1, max(2, floor(sqrt(K))), 20)` and warns with the value;
  that fallback depends only on the number of traits, so use
  [`suggest_n_factors`](https://diogro.github.io/stanimal/reference/suggest_n_factors.md)
  to choose it from the data when the factors themselves are meant to be
  interpreted. Ignored otherwise.

- hs_global_scale, hs_slab_scale:

  Positive scales of the regularized-horseshoe prior on factor loadings:
  the global half-Cauchy scale and the slab scale, which limits the
  loading's prior standard deviation rather than bounding its realized
  value. For ordinary factor G, communality is \\q/(1+q)\\, where \\q\\
  is the random sum of squared unnormalized loadings. Its prior
  distribution depends on both scales, the local scales, the number of
  factors and column decay; it is not determined by the slab alone. The
  shared-factor model does not row-normalize its loadings, so its
  communality is a sum of squares on the standardized response scale,
  not a correlation-scale proportion. Report the settings, especially
  where data are weak. These arguments are only used by
  `genetic_structure = "factor"`; explicitly supplying them elsewhere
  warns. See Piironen and Vehtari (2017) on choosing the global scale.

- column_decay:

  Standard-deviation multiplier for successive factor columns, between 0
  and 1. Column `m` is multiplied by `column_decay^(m - 1)`, so values
  below 1 favour decreasing factor magnitudes and make the factor labels
  interpretable. The default 0.8 orders the columns without forcing a
  strict hierarchy; with `column_decay = 1` the columns are exchangeable
  a priori and their labels are free to swap between chains. How strong
  the decay needs to be depends on how many columns have to be told
  apart: with two columns of comparable size 0.8 is often too mild and
  0.5 is what separates them, while a strong decay works against a model
  with many columns, because `0.5^(m - 1)` cuts the prior of the fifth
  column to a sixteenth of the first. This is a deterministic prior on
  the column order, not a learned decay parameter; it is used by both
  factor structures, including the shared-factor model. Explicitly
  supplying it outside `genetic_structure = "factor"` warns that it is
  ignored.

- draws:

  Number of draws from the approximation used for its reported means,
  standard deviations and median absolute deviations. A whole number.

- seed:

  Optional seed for optimization and approximation draws. If omitted, a
  seed is drawn from R's random-number generator and recorded in the
  result.

- correlation_prior:

  Prior on the genetic and residual correlation matrices of the
  unstructured multivariate model. `"lkj"` (default) is
  LKJ(`lkj_prior`), which shrinks every correlation toward zero.
  `"size"` writes each correlation matrix as one dense size factor plus
  an LKJ remainder, \\\Omega = D(ll^T + R)D\\ with \\R \sim\\
  LKJ(`lkj_prior`) and \\D\\ the row normalisation, and estimates where
  the correlations are shrunk to: the size loadings \\l_k = \mu + \sigma
  z_k\\ are pooled around a mean loading with \\\rho = \mu^2/(1+\mu^2)
  \sim\\ Beta(1, 1), \\\sigma \sim\\ half-normal(0, 1) and \\z_k \sim
  N(0, 1)\\. `G` and `E` each get their own. It does not lower the rank:
  the factor moves the point the prior shrinks toward, and with \\\rho =
  \sigma = 0\\ the prior is the LKJ one. With the default `prior_basis`
  it is not needed to avoid the shrinkage that an LKJ prior on the
  traits causes when traits share a size axis. Use it to check whether
  `G` depends on the prior. With few individuals and low heritabilities
  it overestimates the heritabilities and the genetic correlations. It
  needs `genetic_structure = "unstructured"` and cannot be combined with
  `model_file`. The fits add `rho_G`, `rho_E`, `sigma_size_G`,
  `sigma_size_E`, the size loadings on the correlation scale
  `size_loadings_G` and `size_loadings_E`, and `integration_G` and
  `integration_E`, the relative eigenvalue variance of each correlation
  matrix (0 for no correlation, 1 for a single axis). Sampling is slower
  than with `"lkj"`, about three times in the tests.

- prior_basis:

  The axes on which the scale and LKJ priors of the unstructured
  multivariate model act. `"phenotypic"` (default) is the principal axes
  of the residual phenotypic covariance: \\G = T G_b T^T\\ and \\E = T
  E_b T^T\\, with \\T\\ the eigenvectors of the residual phenotypic
  covariance of the standardized traits scaled by the square roots of
  their eigenvalues, and the priors on \\G_b\\ and \\E_b\\. Because
  \\G_b + E_b\\ is then close to the identity, the priors shrink `G`
  toward the shape of `P` rather than toward uncorrelated traits, which
  is what the LKJ prior does to strongly integrated traits when it acts
  on the traits themselves. The heritabilities of the axes (`h2_basis`)
  are pooled toward a common value: \\\mathrm{logit}(h^2_k) =
  \mathrm{logit}(h^2_c) + \tau z_k\\ with \\z_k \sim N(0, 1)\\, \\h^2_c
  \sim\\ Beta(`beta_prior`) (`h2_common`) and \\\tau \sim\\
  half-normal(0, 0.5) (`tau_h2`). The trait heritabilities `h2` are
  derived. The likelihood is unchanged and stays on the traits, so
  incomplete records,
  [`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
  and every reported quantity are those of the traits, and fits in
  different bases are compared directly. `"traits"` puts the priors on
  the traits themselves, with an independent Beta(`beta_prior`) prior on
  each trait heritability, which was the default up to version 0.9.1.
  Use it for fits to
  [`size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md)
  scores, where pooling would shrink a difference in heritability
  between size and shape. A numeric `K` by `K` matrix is used as \\T\\
  itself, on the scale of the standardized traits. A rotated basis needs
  unstructured `G` and `E`, `correlation_prior = "lkj"`, at least two
  traits and no `model_file`. Every other model has its priors on the
  traits, and for those the default is `"traits"`. With incomplete
  records `"phenotypic"` needs every pair of traits observed together in
  at least two individuals. The matrix used is returned in
  `attr(fit, "prior_basis")`.

- ...:

  additional parameters for stan sampling

- covariance_structure:

  Covariance structure for `lm_phen_cov_laplace`, as in
  [`lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md):
  `"unstructured"` (default) or `"factor"`.

## Value

An object of class `stanimal_laplace`, a list with

- `summary` a data frame of posterior means and standard deviations for
  the covariance quantities the model reports, on the original data
  scale. Quantities are labelled with the column names of `Y` (and `X`
  for `beta`), e.g. `G[wing,tail]` and `h2[tail]`, as
  [`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md)
  names sampler fits; an unnamed `Y` keeps Stan's indices (`G[2,1]`).

- `draws` the draws from the approximation, for inspection only, with
  the same labels.

- `y_names`, `x_names` the column names of `Y` and `X`.

- `elapsed` seconds the fit took.

- `call` the matched call.

It is not a posterior sample and the draw-based functions refuse it. Use
it to check that the sampler and a Laplace approximation find the same
region, to screen many trait sets quickly, or to get a covariance when a
full fit is too slow, and not to report a heritability with an interval.

## Details

The approximation is Gaussian on the unconstrained parameter scale,
centred on the mode, with covariance taken from the curvature there.
Quantities on their reported scales are transformations of those draws.
The approximation is poor wherever the posterior is skewed, and the
diagonal of a covariance matrix is the first place that happens, so a
standard deviation for a variance or a heritability is the least
trustworthy number these functions return. In bivariate animal models
with 120 individuals the means came out systematically below the
sampler's, by up to 0.18 on entries of order one, because the mode sits
below the mean when the posterior is skewed, and the standard deviation
of the smallest variance was about 40% too wide.

Only `cmdstanr` can run the approximation; there is no `rstan`
equivalent, so the functions error when it is not installed rather than
falling back to sampling. Optimization and CmdStan failures and warnings
are surfaced; there is no automatic retry. If the Laplace stage fails,
its CmdStan output is included in the error. The mode is written with
high precision to avoid loss of precision when CmdStan reads a
correlation Cholesky factor back in.

## See also

[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md),
[`lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)

# Stanimal

Bayesian animal models in Stan, with a focus on estimating the
**additive genetic covariance matrix (G)** of one or more traits from a
known relationship matrix. It is meant for many traits measured on a
moderate number of individuals. The likelihood is cheap in the number of
traits, and the dense relationship matrix is what limits the number of
individuals (see the cost notes under [Multivariate
model](#multivariate-model)).

Fits use [CmdStan](https://mc-stan.org/cmdstanr/) through `cmdstanr`
(default) or `rstan`.

## Install

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"pak"``, quietly ``=`` ``TRUE``)``)`\
`    `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"pak"``)`\
[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"cmdstanr"``, repos ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"https://stan-dev.r-universe.dev"``,`\
`                                       `[`getOption`](https://rdrr.io/r/base/options.html)`(``"repos"``)``)``)`\
`cmdstanr``::`[`install_cmdstan`](https://mc-stan.org/cmdstanr/reference/install_cmdstan.html)`(``)`\
`pak``::`[`pkg_install`](https://pak.r-lib.org/reference/pkg_install.html)`(``"diogro/stanimal"``)`

Requires R 4.0.0 or later.

## Quick start with the bundled data

The package ships two real datasets, both measured on the same 35
cranial landmarks:

- `ratones_morpho`: 329 mice from the artificial-selection experiment of
  [Penna et al. (2017)](https://doi.org/10.1111/evo.13304), with sex,
  age, generation and selection line;
- `opossum` and `opossum_grm`: 553 opossums from [Porto et
  al. (2016)](https://doi.org/10.1534/genetics.116.189431), with sex and
  age, and the genomic relationship matrix built from their 3,696
  markers.

The rows of each data frame are named with the individual IDs, so the
relationship matrix is matched to the records by name:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`\
`traits`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"IS_PM"``, ``"NSL_NA"``, ``"PT_BA"``, ``"BA_OPI"``)`\
`opossum``[``traits``]`` ``<-`` `[`log`](https://rdrr.io/r/base/Log.html)`(``opossum``[``traits``]``)``   ``# morphometrics on the log scale`\
\
`design`` ``<-`` `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``IS_PM``, ``NSL_NA``, ``PT_BA``, ``BA_OPI``)`` ``~`` ``sex`` ``+`` ``age``,`\
`                        ``opossum``)`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design``$``Y``, ``design``$``X``,`\
`                  ``opossum_grm``[`[`rownames`](https://rdrr.io/r/base/colnames.html)`(``design``$``Y``)``, `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``design``$``Y``)``]``)`\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"h2"``, ``"corrG"``)``)`

The [mouse data
article](https://diogro.github.io/stanimal/articles/ratones.html) fits
the mouse data and plots the results, building the relationship matrix
from the dam and sire recorded on each mouse.

## Usage

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`\
\
`# Y: trait matrix (individuals in rows), one record per individual`\
`# X: fixed effects model matrix (full column rank, and able to represent a`\
`#    constant: include an intercept column). Optional: leave it out for an`\
`#    intercept-only fit`\
`# A: relationship matrix, same individual order as Y and X`\
`A`` ``<-`` `[`makeA`](https://diogro.github.io/stanimal/reference/makeA.md)`(``pedigree``)``                   ``# or genomic_relationship(genotypes)`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``)`

`Y` can be a vector (univariate) or a matrix (multivariate). `X` is
optional: `lmm_animal(Y, A = A)` fits an intercept-only model, with the
intercept named `(Intercept)` in the `beta` draws. `A` must be symmetric
and positive definite; if it is only positive semidefinite (duplicated
individuals, for example), fit with `blend_A = TRUE`. When `A` and the
rows of `Y` are both named, `A` is put in the row order of `Y`; names
that disagree are an error. Without names, the rows are assumed to be in
the same order and only the dimensions are checked.

### Univariate models

The univariate model estimates a total standard deviation and the
heritability, with a half-normal prior on the first and a
`beta(beta_prior)` prior on h2. The default `beta_prior = c(1, 1)` is
flat on h2. `sigma_G` and `sigma_E` are reported as derived quantities.

\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``y``, ``X``, ``A``, beta_prior ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``2``)``)`

### Multivariate model

The multivariate model estimates `G` and the residual covariance `E`
directly. Each is a vector of scales times an LKJ-distributed
correlation matrix. The scales of the standardized responses are written
as `s_G = sqrt(h2) s_P` and `s_E = sqrt(1 - h2) s_P`, with a half-normal
prior on the phenotypic scale `s_P` and `beta_prior` on the
heritabilities (flat by default). By default these priors act on a
rotated basis and not on the traits themselves (`prior_basis`, below).

- `lkj_prior` sets the LKJ shape for both unstructured correlation
  matrices (default 2; 1 is uniform over matrices, larger adds shrinkage
  toward zero). Even at 1, individual pairwise correlations concentrate
  more strongly around zero as the number of traits increases. An
  unstructured `G` uses it even with diagonal `E`; factor `G` uses it
  only for unstructured `E`.
- `correlation_prior = "size"` replaces the LKJ prior on the
  correlations with a size-factor prior, for traits that share a size
  axis (many measurements of one structure). An LKJ prior on the traits
  shrinks every correlation toward zero, and when the true correlations
  are large that shrinkage pulls the genetic correlations, and with them
  the heritabilities, far down. The default `prior_basis` removes most
  of that bias, so use the size prior as a check on the default and not
  as a replacement: if `G` changes between the two, it depends on the
  prior. In simulations the size prior was more accurate for 12 strongly
  integrated traits with 150 individuals, but with the same number of
  individuals and heritabilities of 0.05 to 0.1 it had the largest error
  of five priors, inflating both the heritabilities and the genetic
  correlations. The size prior writes each correlation matrix as one
  dense factor plus an LKJ remainder, \\(\Omega = D(ll^\top + R)D\\),
  with \\(R \sim\\) LKJ(`lkj_prior`), \\(D\\) the row normalisation and
  loadings \\(l_k = \mu + \sigma z_k\\) pooled around a mean loading
  (\\(\mu^2/(1+\mu^2) \sim\\) Beta(1, 1), \\(\sigma \sim\\)
  half-normal(0, 1), \\(z_k \sim N(0, 1)\\)), so the data decide where
  the correlations are shrunk to. It does not lower the rank, and with
  \\(\mu = \sigma = 0\\) it is the LKJ prior. It needs an unstructured
  `G`. The fit adds `rho_G`, `rho_E`, `sigma_size_G`, `sigma_size_E`,
  `size_loadings_G`, `size_loadings_E` and the relative eigenvalue
  variance of each correlation matrix, `integration_G` and
  `integration_E`. Sampling is about three times slower than with LKJ.
- `prior_basis = "phenotypic"` (default) places these priors on the
  principal axes of the residual phenotypic covariance instead of on the
  traits, so they shrink `G` toward the shape of `P` and not toward
  uncorrelated traits. The heritabilities of the axes are pooled toward
  a common value, `logit(h2_basis) = logit(h2_common) + tau_h2 z`, with
  `beta_prior` on `h2_common` and `tau_h2 ~ half-normal(0, 0.5)`, and
  the trait heritabilities `h2` are derived. The likelihood stays on the
  traits, so incomplete records,
  [`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
  and every reported quantity are those of the traits. In ten replicates
  of seven simulated scenarios with 12 traits it recovered `G` where the
  trait-basis LKJ prior shrank it (traits sharing a size axis, relative
  error 0.018 against 0.83 with 600 individuals), matched or slightly
  improved on it where there was no such axis, and converged in every
  fit. Its known costs are a slightly worse `G` when heritabilities are
  low (about 0.1), and mean heritabilities overestimated by about 0.1
  with 150 individuals. `prior_basis = "traits"` puts LKJ and an
  independent `beta_prior` on each trait heritability, the default up to
  version 0.9.1. The basis applies to unstructured `G` and `E` with the
  LKJ prior; every other model keeps its priors on the traits.
- `residual_structure = "unstructured"` (default) fits a full residual
  covariance. `"diagonal"` assumes independent residuals, which pushes
  environmental covariance between traits into `G` and inflates
  heritability, so it is not recommended when estimating `G`.
- Breeding values are marginalized using the eigendecomposition of `A`,
  so the model has no per-individual random effects. This is much faster
  than sampling breeding values and mixes better, and the likelihood
  only needs the eigenvalues of `A`, which is why a singular `A` works
  once it is regularized with `blend_A = TRUE`.
- The per-individual likelihoods are also whitened by the residual
  Cholesky factor and rotated into a single eigendecomposition of
  \\(E^{-1/2}GE^{-1/2}\\), so an evaluation costs \\(O(NK^2 + K^3)\\)
  rather than \\(O(NK^3)\\). The model scales to dozens of traits
  (e.g. 40) without per-individual Cholesky factorizations. When the
  eigenvalues of \\(E^{-1/2}GE^{-1/2}\\) are nearly coincident (at
  initialization, or when `G` is roughly proportional to `E`), the model
  falls back to a per-individual Cholesky evaluation, whose gradient is
  well behaved.
- Fitting many traits is still computationally heavy even though the
  likelihood is cheap: an unstructured `G` at `K = 40` has roughly 1,700
  parameters, and NUTS needs many leapfrog steps, so one fit can take an
  hour or more. Fewer `iter`, a larger `lkj_prior`, or
  `residual_structure = "diagonal"` make fits faster.
- The number of individuals is what does not scale. `A` is dense, and
  [`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
  eigendecomposes it once per fit, in R, before sampling: \\(O(N^3)\\)
  time and \\(O(N^2)\\) memory, about two seconds at 1,000 individuals,
  half a minute at 2,000 and a minute at 4,000. That cost is paid once,
  and afterwards an evaluation is linear in \\(N\\): with many traits,
  sampling dominates and the decomposition is a small fraction of the
  fit (at 4,000 individuals and `K = 3`, about a minute out of ten),
  while with few traits and short runs it can be most of it (at 4,000
  individuals univariate, about 70% of 500 iterations). The package
  targets many traits on hundreds to a few thousand individuals. For
  cohorts in the tens of thousands, where the dense relationship matrix
  is the bottleneck, use an engine that works with the sparse inverse of
  `A`, such as [ASReml](https://asreml.locustware.com/).

#### Sparse factor models for G and E

When the number of traits is large, an unstructured `G` and `E` need
\\(O(K^2)\\) parameters and become expensive to estimate. Two
factor-structured alternatives are available.

**Factor `G`.** `genetic_structure = "factor"` models the genetic
covariance as

\\\[G = \mathrm{diag}(s_G)(\Lambda\Lambda^\top +
\Psi)\mathrm{diag}(s_G),\\\]

with sparse loadings \\(\Lambda\\) on the correlation scale and diagonal
uniqueness \\(\Psi\\). The loadings have regularized-horseshoe priors,
and `column_decay` can favour factors in decreasing order. `n_factors`
sets the number of factors; if omitted, a sublinear default is used.

The two scales are parameterized as a phenotypic scale \\(s_P\\) and a
heritability \\(h^2\\) per trait, with \\(s_G = \sqrt{h^2}\\,s_P\\) and
\\(s_E = \sqrt{1-h^2}\\,s_P\\), so `beta_prior` is a beta prior on the
trait heritabilities (default `c(1, 1)`, flat on \\(h^2\\)). The
parameterization changes the prior. The response is standardized trait
by trait, so \\(s_G^2 + s_E^2\\) is that trait’s phenotypic variance and
the data pin it near 1: independent half-normal priors on \\(s_G\\) and
\\(s_E\\) are priors on a circle, and the density they induce on
\\(h^2\\) is \\(1/\sqrt{h^2(1-h^2)}\\), which puts about 14% of its mass
below 0.05 and 14% above 0.95 and makes a moderate heritability the
least likely answer a priori. At the sample sizes these models are used
at, the likelihood is weak enough for that prior to matter, so two fits
of the same data can sit at opposite ends of the range. Writing the
scales in terms of \\(h^2\\) and \\(s_P\\) leaves the prior on \\(h^2\\)
explicit, with \\(s_P\\), which the data determine, as the free scale.

\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``log_traits``, ``X``, ``A``,`\
`                  genetic_structure ``=`` ``"factor"``, n_factors ``=`` ``3``)`\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"loadings"``, ``"factor_magnitude"``)``)`

**Shared factors for `G` and `E`.**
`residual_structure = "shared_factor"` uses the same latent factors for
genetic and residual covariance:

\\\[G = \Lambda\mathrm{diag}(h^2\_{\text{factor}})\Lambda^\top +
\mathrm{diag}(\Psi_G), \qquad E =
\Lambda\mathrm{diag}(1-h^2\_{\text{factor}})\Lambda^\top +
\mathrm{diag}(\Psi_E),\\\]

so each factor has a heritability. This follows the sparse factor model
of [Runcie and Mukherjee
(2013)](https://doi.org/10.1534/genetics.113.151217) (“Bayesian Sparse
Factor Analysis of Genetic Covariance Matrices”, *Genetics*;
[arXiv:1211.3706](https://arxiv.org/abs/1211.3706)). It requires
`genetic_structure = "factor"`:

\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``log_traits``, ``X``, ``A``,`\
`                  genetic_structure ``=`` ``"factor"``,`\
`                  residual_structure ``=`` ``"shared_factor"``,`\
`                  n_factors ``=`` ``3``)`\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"factor_heritability"``, ``"G"``, ``"E"``)``)`

Factor fits report `loadings`, `factor_magnitude`,
`factor_heritability`, `uniqueness` and `communality`. `communality[k]`
is the variance that trait `k` shares through the factors, and
`uniqueness[k]` is its trait-specific remainder. In the ordinary factor
model they are on the correlation scale, so
`communality + uniqueness = 1`; multiplying them by `s_G[k]^2` gives the
common and unique genetic variances. In shared-factor fits,
`uniqueness = genetic_uniqueness + residual_uniqueness` and
`factor_heritability[m]` is the genetic share of factor `m`.
`factor_magnitude[m]` is the squared norm of loading column `m` across
traits, not a per-trait quantity. Loadings and factor magnitudes both
depend on how the factors are oriented, and nothing in the model fixes
that orientation except the prior: two solutions with the same `G` can
differ by a rotation, a sign flip or a permutation of the columns. So
interpret `G`, `E`, the communalities and the uniquenesses. A poor
`Rhat` on `loadings` or `factor_magnitude` alone means the orientation
moved between chains, and the fit of `G` can still be good. Lowering
`column_decay` orders the columns and makes the magnitudes comparable.
The factor prior reduces the number of covariance parameters, but the
current Stan models still use a \\(K \times K\\) eigendecomposition, so
the factor structures reduce the parameter count more than the
linear-algebra cost. The [factor
model](https://diogro.github.io/stanimal/articles/factor-model.html) and
[structure
comparison](https://diogro.github.io/stanimal/articles/structure-comparison.html)
articles show both alternatives.

For ordinary factor `G` and factor `P`, communality is `q / (1 + q)`,
where `q` is the random sum of squared unnormalized loadings. Its prior
depends on the global and slab scales, local scales, factor count and
decay, not on the slab alone. The following simulates its marginal prior
for one trait (the global scale is shared across traits within each
draw):

\
`prior_communality`` ``<-`` ``function``(``m``, ``n`` ``=`` ``5000``, ``global`` ``=`` ``1``, ``slab`` ``=`` ``1``, ``decay`` ``=`` ``0.8``)`` ``{`\
`  ``tau`` ``<-`` `[`abs`](https://rdrr.io/r/base/MathFun.html)`(`[`rcauchy`](https://rdrr.io/r/stats/Cauchy.html)`(``n``, scale ``=`` ``global``)``)`\
`  ``local`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(`[`rcauchy`](https://rdrr.io/r/stats/Cauchy.html)`(``n`` ``*`` ``m``)``)``, ``n``, ``m``)`\
`  ``raw`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``m``)``, ``n``, ``m``)`\
`  ``v`` ``<-`` `[`pmin`](https://rdrr.io/r/base/Extremes.html)`(``(``local`` ``*`` ``tau`` ``*`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``decay``^``(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``m``)`` ``-`` ``1``)``, each ``=`` ``n``)``)``^``2``, ``1e150``)`\
`  ``q`` ``<-`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``raw``^``2`` ``*`` ``(``slab``^``2`` ``*`` ``v`` ``/`` ``(``slab``^``2`` ``+`` ``v``)``)``)`\
`  ``q`` ``/`` ``(``1`` ``+`` ``q``)`\
`}`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``202``)`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``, ``4``)``, ``function``(``m``)`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``prior_communality``(``m``)``)``)`

In the shared-factor model loadings are not row-normalized; its
communality is a sum of squares on the standardized response scale, not
a correlation-scale proportion, so this simulation does not apply.

#### Choosing the number of factors

`n_factors` matters most: too few factors underfit the covariance, and
too many split one direction across several columns, which makes the
loadings rotate. Two helpers suggest a number from the data:

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`suggested`` ``<-`` `[`suggest_n_factors`](https://diogro.github.io/stanimal/reference/suggest_n_factors.md)`(``log_traits``, ``X``)``      ``# parallel analysis`\
`scree`` ``<-`` `[`scree_eigenvalues`](https://diogro.github.io/stanimal/reference/scree_eigenvalues.md)`(``log_traits``, ``X``)``          ``# the table behind the plot`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``scree``, reference ``=`` ``suggested``)``                 ``# scree plot with the cutoffs`

[`suggest_n_factors()`](https://diogro.github.io/stanimal/reference/suggest_n_factors.md)
runs a parallel analysis (Horn 1965). It compares the eigenvalues of the
residual trait correlation matrix with those of data that has no shared
structure, after removing the same fixed effects, and counts the
components that clear the cutoff. Because the cutoff accounts for the
sample size, the number of traits and the covariates, it is more
reliable than keeping the eigenvalues above one or judging the elbow by
eye.

The result is an **upper bound**. On the mouse morphometric data it
keeps seven dimensions, but the first two carry 28% and 11% of the
variance, while the seventh clears its cutoff by only 0.003.
`attr(suggested, "share")` reports how much of the variance the retained
components take, and `attr(suggested, "retained")` is the raw count,
which is `0` when no component exceeds the noise. Read the scree plot
and stop where the eigenvalues flatten; that is the number of factors
you can interpret. If you only want `P` or `G`, a few more do no harm as
long as `column_decay` keeps the columns ordered.

The [factor model for P
article](https://diogro.github.io/stanimal/articles/factor-phenotypic-covariance.html)
shows this on the mouse data. The scree on the 35 log traits shows two
components at 28% and 11% and then a flat tail. A three-factor fit gives
bimodal communalities (`Rhat` around 1.5 across four chains), because
the data do not support a third direction. Two factors converge, but
only with a decay strong enough to separate the two columns: at
`column_decay = 0.8` their magnitudes were 6.0 and 6.7 with `Rhat` 1.5,
while `0.5` gave 7.8 and 5.0 with `Rhat` 1.0.

`column_decay` (default `0.8`) multiplies the prior standard deviation
of column `m` by `column_decay^(m - 1)`, which is what stops the factor
labels from swapping between chains. With `column_decay = 1` the columns
are exchangeable a priori, and `factor_magnitude` can report large
`Rhat` values on a fit whose `G` has converged. Falling back to the
default `n_factors` warns with the number it used, because that fallback
only sees the number of traits.

The decay needed depends on the number of columns. Few factors need
*more* shrinkage than many: with two columns of comparable size, `0.8`
is often too mild and their labels still swap, while a broader model
wants the mild default, because `0.5^(m - 1)` shrinks the prior of the
fifth column to a sixteenth of the first. So lower `column_decay` when a
fit with two or three factors has `factor_magnitude` `Rhat` values well
above one, and leave it at the default when there are many.

### Output

With the default `cmd_stan = TRUE`,
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
returns a `CmdStanMCMC` object, so the usual cmdstanr, posterior and
bayesplot tools work directly:

\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``)``          ``# multivariate, so the fit holds G, E and h2`\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"G"``, ``"E"``, ``"h2"``)``)`\
`fit``$``draws``(``"G"``, format ``=`` ``"draws_matrix"``)`\
\
`bayesplot``::`[`mcmc_trace`](https://mc-stan.org/bayesplot/reference/MCMC-traces.html)`(``fit``$``draws``(``"h2"``)``)`\
`bayesplot``::`[`mcmc_intervals`](https://mc-stan.org/bayesplot/reference/MCMC-intervals.html)`(``fit``$``draws``(``"corrG"``)``)`\
`bayesplot``::`[`mcmc_nuts_energy`](https://mc-stan.org/bayesplot/reference/MCMC-nuts.html)`(``bayesplot``::`[`nuts_params`](https://mc-stan.org/bayesplot/reference/bayesplot-extractors.html)`(``fit``)``)`

Variables are reported on the **original scale** of the data:

| Model | Variables |
|----|----|
| Multivariate | `G`, `E`, `P = G + E`, `corrG`, `h2`, `sigma_G`, `sigma_E`, `beta[trait, j]` |
| Univariate | `h2`, `sigma_G`, `sigma_E` (standard deviations), `beta[j]` |

Fixed effects are `beta[j]` (univariate) or `beta[trait, j]` for column
`j` of `X`. To get draws named after the columns of `X` (for example
`beta[2,age]`), use:

\
[`rename_beta`](https://diogro.github.io/stanimal/reference/rename_beta.md)`(``fit``, ``"beta"``)`

With `cmd_stan = FALSE` the fit is a `stanfit` object from `rstan`, with
`beta` already named after the columns of `X`.

#### Covariance matrices as matrices

`fit$draws()` reports `G` one element per variable (`G[1,1]`, `G[2,1]`,
…), so rebuilding a matrix means matching and reshaping names.
[`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md)
does that and returns arrays indexed by trait, with draws last and every
dimension named:

\
`d`` ``<-`` `[`fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.md)`(``fit``)`\
`d``$``G``                                ``# traits x traits x draws`\
`d``$``E`\
`d``$``corrG`\
`d``$``corrE``                            ``# derived from the E draws`\
`d``$``h2``                               ``# traits x draws`\
`d``$``beta``                             ``# traits x terms x draws`\
\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"G"``)``, ``2``)``     ``# posterior mean G, as a matrix`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"corrE"``)``, ``2``)`\
[`draws_quantile`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"corrG"``, probs ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.05``, ``0.95``)``)``   ``# 90% interval per element`

[`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md)
also accepts
[`lmm_animal_gibbs()`](https://diogro.github.io/stanimal/reference/lmm_animal_gibbs.md)
fits (returning its `R` as `E`),
[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
fits, `posterior` draws objects and the output of
[`back_transform()`](https://diogro.github.io/stanimal/reference/back_transform.md).
Quantities the fit does not report, such as `corrE` or `P`, are derived
from the ones it does.

For an unstructured or ordinary factor-G animal fit,
`plot_prior_posterior(fit)` and `plot_forest(fit)` compare
heritabilities and genetic correlations with the priors recorded by the
fit. Factor-G correlations are simulated from the fitted horseshoe and
factor settings, not an LKJ prior. In a factor-G model, `lkj_prior` is
used for residual correlations when E is unstructured; it is not used
when E is diagonal. The default trait labels come from the fit.
Shared-factor or custom models, bare draws and older fits without
complete prior metadata need an explicit `prior` data frame in the
format returned by
[`animal_prior_draws()`](https://diogro.github.io/stanimal/reference/animal_prior_draws.md).
Its names and types must match the posterior; the caller must ensure its
distribution matches the model. For example, a bare two-trait draw
object with a known unstructured variance prior can be compared with
`plot_prior_posterior(draws, trait_names = c("a", "b"), prior = animal_prior_draws(2, trait_names = c("a", "b")))`.
For a multivariate unstructured-G fit, a different explicit `lkj_prior`
warns because the comparison no longer uses the fitted prior. For a
factor-G fit, any explicit `lkj_prior` warns that it is ignored by the
plot, which does not display residual correlations. It also warns when
supplied with `prior`, or for a univariate fit.

### Model comparison and predictive checks

Fits can be compared by leave-one-out cross-validation with the
[`loo`](https://mc-stan.org/loo/) package:

\
[`fit_loo`](https://diogro.github.io/stanimal/reference/fit_loo.md)`(``fit``)``                                   ``# PSIS-LOO`\
`# with a second fit to the same response:`\
`# loo::loo_compare(fit_loo(fit), fit_loo(fit2))`

[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
also takes `criterion = "waic"`, and `loo(fit)` works if `stanimal` and
`loo` are both loaded.

Each pointwise term leaves out one individual. Relatives share breeding
values, so an animal model does not factorize over individuals; for each
posterior draw,
[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
computes the density of an animal’s observed traits given every other
animal, from the draws of `G`, `E` and `beta` (the leave-one-out of a
non-factorized normal model, [Bürkner, Gabry & Vehtari
2021](https://doi.org/10.1007/s00180-020-01045-4)). Missing traits are
allowed: an animal’s own gaps are integrated out, and the gaps of the
others are conditioned on at their sampled values (`Y_mis`), which keeps
the importance sampling exact. The cost is one decomposition of `A`
(pass `eigen_A` to reuse one) and two `N x N` by `N x K` products per
draw. `unit = "record"` gives the older criterion, one term per record
rotated by the eigenvectors of `A`, for complete responses only.
Phenotypic fits use their own per-individual terms, with gaps integrated
out.

Compare fits to the same response values and missingness. The terms are
densities of the standardized response, so the absolute ELPD carries a
data-dependent constant that cancels between fits to the same response.
A custom `model_file` is refused for individual-level terms, since its
likelihood may differ; bare draw matrices and older fits without
response metadata fall back to their `log_lik` with a warning. Check
`fit_loo(fit)$diagnostics$pareto_k` before trusting a comparison;
`attr(fit_loo(fit), "units")` names the animal behind each term.

To check whether the model reproduces the data, replicate the response
from the posterior:

\
`pp`` ``<-`` `[`posterior_predictive`](https://diogro.github.io/stanimal/reference/posterior_predictive.md)`(``fit``, ndraws ``=`` ``100``)`\
`pp``        ``# observed means, SDs and correlations against the replicates`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``pp``)``  ``# the replicate distributions`

The replicate is `X beta + u + e` for an animal fit, with
`u ~ N(0, A ⊗ G)` and `e ~ N(0, I ⊗ E)`, and `X beta + e` with
`e ~ N(0, P)` for a phenotypic one, using the draws the fit reports.
[`print()`](https://rdrr.io/r/base/print.html) compares observed means,
SDs and pairwise correlations with the replicates using the same
observed entries for each statistic. It gives a 95% replicate interval
and `p`, the share at or above the observed value. These posterior
predictive tail probabilities are not generally uniform under a correct
model because the data are used twice; extremes can flag a discrepancy,
while a middling value does not establish a good fit.

### Breeding values

An animal model estimates the covariance structure. It does not report
what any individual’s additive value is, because the breeding values are
integrated out of the likelihood, which is what lets the model scale to
many individuals and traits.
[`breeding_values()`](https://diogro.github.io/stanimal/reference/breeding_values.md)
predicts them from the fitted covariance:

\
`# ebv <- breeding_values(fit)`\
`# ebv                # the first individuals, with standard errors and reliability`\
`# ebv$values         # individuals x traits, on the response scale`\
`# ebv$reliability    # 1 - Var(u | observed y) / (A_nn G_kk), between 0 and 1`

The prediction is the conditional mean

\\\[\hat u = (A \otimes G)\\,V^{-1}(y - X\beta), \qquad V = A \otimes
G + I \otimes E,\\\]

evaluated at the posterior means of `G`, `E` and `beta` for a complete
response. That makes it an empirical Bayes estimate: uncertainty in the
covariance parameters is not propagated, and `se` is conditional on
them. The calculation uses an eigendecomposition of `A` and one `k` by
`k` solve per individual.

Two consequences of the formula:

- **The predictions are shrunk.** Each one sits between the individual’s
  own deviation from the fixed effects and the mean of its relatives,
  and moves toward the middle as the information about it thins out: a
  lone individual with one record lands near `h2` times its deviation,
  one with many measured relatives moves toward their average. The
  ranking by breeding value therefore differs from the ranking by
  measurement.
- **Missing values are imputed.** The point prediction uses the mean of
  the imputations from
  [`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md).
  Because the predictor is linear, using the exact conditional mean of
  the gaps at the plug-in parameters would give the exact conditional
  prediction; the sampled imputations instead use varying posterior
  parameters, making that match approximate. The SE and reliability
  condition on the observed entries and account for missing-response
  uncertainty at the plug-in parameters. They do not include
  covariance-parameter posterior uncertainty.

For `m` gaps the SE calculation forms and factorizes a dense `m` by `m`
matrix; `se = FALSE` skips that cost.

`reliability` is the share of a trait’s additive variance that the
prediction accounts for, between 0 and 1. It is a conditional variance
at the posterior means, not a posterior distribution of `u`: a per-draw
version would sample `u` in `generated quantities` at `O(N K^3)` per
draw and store `N K` numbers per draw, which the package does not do.

### Formula interface

[`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
builds `Y` and `X` from a formula and a data frame:

\
`design`` ``<-`` `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``t1``, ``t2``)`` ``~`` ``age`` ``+`` ``sex``, data ``=`` ``dat``)`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design``$``Y``, ``design``$``X``, ``A``)`

- the left-hand side is a single response or a
  [`cbind()`](https://rdrr.io/r/base/cbind.html) of several traits, and
  the columns of `Y` are named after them;
- `X` is the fixed-effects design matrix, so its columns match the
  `beta` draws reported by the fit; factors are dummy-coded and the
  intercept is kept unless the formula removes it, which is only allowed
  when the remaining columns still sum to a constant (the 0/1 indicators
  of a factor, for example, but not `y ~ 0 + x`), because the models
  centre the responses and report their mean back through the design;
- random-effect terms such as `(1 | animal)` are ignored, so
  `lme4`-style formulas can be reused unchanged; relatedness is supplied
  through `A`;
- rows with missing *predictors* are dropped
  (`na.action = stats::na.omit` by default), and the individuals kept,
  in row order, are returned in `attr(design, "individuals")`. Missing
  *responses* are kept and integrated out by the model. Because `Y`
  keeps the individuals as row names, a named `A` is reordered to match:

\
[`rownames`](https://rdrr.io/r/base/colnames.html)`(``dat``)`` ``<-`` ``dat``$``id`\
`design`` ``<-`` `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``t1``, ``t2``)`` ``~`` ``age`` ``+`` ``sex``, data ``=`` ``dat``)`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design``$``Y``, ``design``$``X``, ``A``)``   ``# A is reordered to the rows of Y`

With many traits, the [`cbind()`](https://rdrr.io/r/base/cbind.html)
response is easier to assemble from the column names:

\
`traits`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"t1"``, ``"t2"``, ``"t3"``)`\
`f`` ``<-`` `[`reformulate`](https://rdrr.io/r/stats/delete.response.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"age"``, ``"sex"``)``,`\
`                 response ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"cbind(%s)"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``traits``, collapse ``=`` ``", "``)``)``)`\
`design`` ``<-`` `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(``f``, data ``=`` ``dat``)`

The result can be passed to
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md),
[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
and
[`lmm_animal_gibbs()`](https://diogro.github.io/stanimal/reference/lmm_animal_gibbs.md).

[`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
can also build `A`, either from a pedigree (through
[`makeA()`](https://diogro.github.io/stanimal/reference/makeA.md)) or
from a genotype matrix (through
[`genomic_relationship()`](https://diogro.github.io/stanimal/reference/genomic_relationship.md)),
as long as `data` has the individual IDs as row names. `A` is restricted
to the rows kept in `Y`, so ancestors and individuals without records
can stay in the pedigree:

\
[`rownames`](https://rdrr.io/r/base/colnames.html)`(``dat``)`` ``<-`` ``dat``$``id`\
\
`# from a pedigree (first three columns: id, sire, dam)`\
`design`` ``<-`` `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``t1``, ``t2``)`` ``~`` ``age`` ``+`` ``sex``, ``dat``, pedigree ``=`` ``ped``)`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design``$``Y``, ``design``$``X``, ``design``$``A``)`\
\
`# or from genotypes (individuals in rows, markers in columns)`\
`design`` ``<-`` `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``t1``, ``t2``)`` ``~`` ``age`` ``+`` ``sex``, ``dat``, genotypes ``=`` ``M``, blend ``=`` ``0.01``)`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design``$``Y``, ``design``$``X``, ``design``$``A``)`

### Incomplete trait records

Leave the `NA`s in `Y`. A record is used as long as it has one observed
trait.

\
`Y_missing`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``size ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1.2``, ``NA``, ``0.9``)``, shape ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.4``, ``0.7``, ``NA``)``)`\
`# lm_phen_cov(Y_missing)              # each row is evaluated on what it has`\
`# lmm_animal(Y_missing, design$X, A)  # or imputed from the individual's relatives`

The two models handle the gaps differently:

- [`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
  has no relatedness, so the records are independent and a row’s missing
  values can be integrated out analytically: its density is the normal
  on its observed subvector, with the matching submatrix of `P`. Rows
  are grouped by which traits they observe, one Cholesky factor per
  group, and no parameters are added. A row with nothing observed
  carries no likelihood, so it is an error.
- [`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
  cannot do that. With relatedness a missing value is informed by every
  relative’s observed traits, so the marginal does not factorize over
  rows. The gaps become parameters on the standardized response scale,
  reported as `Y_mis`, and a flat prior on them makes the posterior over
  `G`, `E` and `beta` the exact marginal over the observed data. A
  record with nothing observed is allowed here, since its relatives
  still inform it.

For both,
[`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md)
returns the completed data, one dataset per posterior draw:

\
`# on a fit whose response had NAs:`\
`# imp <- imputed_data(fit, ndraws = 100)`\
`# imp                 # each gap: imputed value and its 95% interval`\
`# dim(imp$Y)          # individuals x traits x draws`

The observed entries are the same in every draw and only the missing
cells vary. These are multiple imputations, so do not collapse them into
one filled-in matrix and treat it as data. For an animal fit each gap is
the parameter the sampler produced; a phenotypic fit has no such
parameter, so
[`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md)
draws each gap from its conditional distribution given that row’s
observed traits. `fit$draws("Y_mis")` is not a substitute: it is on the
standardized scale and does not say which individual and trait each
value belongs to.

The animal model has one parameter per gap, which costs little for a few
hundred gaps and slows sampling for tens of thousands. Dropping the
incomplete rows is cheaper, but it discards every trait that *was*
measured on those individuals: with 20% of the entries missing at
random, only about half the rows survive.

### Size and shape reparametrization (when size and shape are of interest)

**Fit size and shape scores when size and shape are themselves the
traits of interest.** Morphometric traits are often dominated by one
size axis, and the default `prior_basis` already handles them as raw
traits: in simulations with 12 such traits, fits to the scores recovered
`G` less accurately than the default (relative error 0.092 against
0.060, and 0.029 against 0.016 for more integrated traits), although
they gave 1.5 to 2 times as many effective draws per gradient
evaluation. Avoid `prior_basis = "traits"` on such raw traits: it is the
prior for the scores, not for the traits they come from.

The share of variance in the first principal component shows how much
one axis dominates:

\
[`pc1_variance_share`](https://diogro.github.io/stanimal/reference/pc1_variance_share.md)`(``log_traits``)``   ``# from 1 / n_traits (no dominant axis) to 1 (a single axis)`

[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
rewrites the traits as log size plus orthogonal shape axes, and
[`back_transform()`](https://diogro.github.io/stanimal/reference/back_transform.md)
maps the posterior draws back to the trait scale:

\
`ss`` ``<-`` `[`size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md)`(``log_traits``)``                  ``# individuals in rows, traits in columns`\
`ss_dat`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``morphology``, ``ss``$``scores``)``        ``# size, shape1, shape2, ...`\
\
`# the response is every score, so the model traits match the ones back_transform()`\
`# expects; build it from ss$traits instead of writing cbind(size, shape1, ...)`\
`f`` ``<-`` `[`reformulate`](https://rdrr.io/r/stats/delete.response.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"sex"``, ``"site"``)``,`\
`                 response ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"cbind(%s)"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``ss``$``traits``, collapse ``=`` ``", "``)``)``)`\
`design`` ``<-`` `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(``f``, ``ss_dat``)`\
`# a separate heritability prior for each score, not one pooled over size and shape`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design``$``Y``, ``design``$``X``, ``A``, prior_basis ``=`` ``"traits"``)`\
\
`post`` ``<-`` `[`back_transform`](https://diogro.github.io/stanimal/reference/back_transform.md)`(``fit``, ``ss``)``               ``# G, E, P, corrG, corrP and h2 on the log scale`\
[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``post``, ``"G"``)``                         ``# posterior mean G`\
[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``post``, ``"h2"``)``                        ``# posterior mean h2 per trait`

[`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md)
accepts that same object and returns all of the draws in one list of
arrays.
[`to_draws_list()`](https://diogro.github.io/stanimal/reference/to_draws_list.md)
reshapes it into one `posterior` draws matrix per quantity, for use with
`posterior` or `bayesplot`.

[`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
warns when the response has three or more traits and its first principal
component explains 80% or more of the variance.

Set `prior_basis = "traits"` when fitting the scores. The default pools
the heritabilities toward a common value, which would shrink a real
difference between size and shape, and rotates the scores back to nearly
the axes of the raw fit.

The LKJ prior is not invariant under this change of traits: with
`prior_basis = "traits"` it acts on correlations between size and shape,
which are expected to be small because the shape axes are principal
components, so a larger `lkj_prior` than for the same traits fitted raw
is often reasonable (see
[`?size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md)).

Size is `rowMeans(Y)` and the shape axes are the principal components of
`Y - size`, so `Y = scores %*% t(loadings)` up to the means and
covariance matrices map exactly as \\(B M B^\top\\). Keeping fewer axes
(`n_shape`) gives a lower-rank, singular covariance in the original
trait space. Heritabilities and genetic correlations are recomputed
after the transformation, since neither is invariant under a change of
traits; `beta` stays on the model scale.
[`back_transform()`](https://diogro.github.io/stanimal/reference/back_transform.md)
also accepts an
[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
fit, in which case it returns `P`, `corrP` and `sigma_P`.

[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
requests `ncol(Y) - 1` shape axes by default. It errors if the centered
shape data have insufficient numerical rank, as can happen with too few
individuals or collinear traits; choose a smaller `n_shape` in that
case. At most `min(nrow(Y) - 1, ncol(Y) - 1)` axes can vary.

Neither size nor shape is defined for an individual with a missing
trait, so
[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
completes the response first. The mean and covariance of the traits are
estimated by maximum likelihood from the values that were measured (EM
under a multivariate normal), and a missing entry is replaced by its
conditional mean given the traits that individual does have. `$gaps`
says how many entries were completed, and `$scores_sd` gives the
standard deviation of each completed score, which matters when comparing
an individual that was missing a trait with one that was not. It is one
completion, not a multiple imputation: the scores are then treated as
data by the model they are passed to.

EM stops with an error if it does not converge or the estimate is
singular; examine the missingness pattern, collinearity and sample size
if that occurs.
[`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
retains the design but warns if its principal-component diagnostic
cannot be computed.

\
`incomplete`` ``<-`` ``log_traits``          ``# a copy, with one value removed`\
`incomplete``[``1``, ``2``]`` ``<-`` ``NA`\
`ss_gaps`` ``<-`` `[`size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md)`(``incomplete``)`\
`ss_gaps``$``gaps``                      ``# entries completed from the trait covariance`\
[`range`](https://rdrr.io/r/base/range.html)`(``ss_gaps``$``scores_sd``)``          ``# 0 for the individuals measured in full`

A row with nothing observed is an error, as are two traits never
measured on the same individual, because their covariance cannot be
estimated.

### Pedigree relationship matrix

[`makeA()`](https://diogro.github.io/stanimal/reference/makeA.md) turns
a pedigree into the additive relationship matrix, using the tabular
method, with parents allowed in any order and unknown parents coded `0`,
`NA` or `""`:

\
`# first three columns: individual, sire, dam`\
`A`` ``<-`` `[`makeA`](https://diogro.github.io/stanimal/reference/makeA.md)`(``pedigree``)`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``)`

Inbreeding is accounted for, so a pedigree with matings between
relatives gives diagonal values above one. A parent that is not one of
the pedigree’s individuals is added as a founder, with a warning; a
pedigree where an individual is its own ancestor is an error.

#### Related founders and metafounders

Founders are unrelated by default. If the base population has structure
(several breeds or populations, or a known relationship among the
founders), pass `Gamma`, the relationship matrix among founders, to
[`makeA()`](https://diogro.github.io/stanimal/reference/makeA.md):

\
`# a three-individual pedigree: founders 1 and 2 and their offspring 3`\
`ped2`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``id ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``, ``3``)``, sire ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``NA``, ``NA``, ``1``)``, dam ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``NA``, ``NA``, ``2``)``)`\
`Gamma`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``0.25``, ``0.25``, ``1``)``, ``2``,`\
`                dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"1"``, ``"2"``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``"1"``, ``"2"``)``)``)`\
`A`` ``<-`` `[`makeA`](https://diogro.github.io/stanimal/reference/makeA.md)`(``ped2``, Gamma ``=`` ``Gamma``)`

Founders are individuals with both parents unknown. `Gamma` can be
matched by founder IDs through its dimnames, or by founder order when it
has no names. This is the \\(A^\Gamma\\) construction for related
founders and metafounders (Legarra et al. 2015): the founder block is
initialized from `Gamma` instead of the identity, and the tabular
recursion propagates those relationships.

For genetic groups or metafounders, assign each founder to a group and
give `Gamma` one row and column per group:

\
`Gamma_groups`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``0.2``, ``0.2``, ``1``)``, ``2``,`\
`                       dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"A"``, ``"B"``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``"A"``, ``"B"``)``)``)`\
`founders`` ``<-`` ``pedigree``$``id``[`[`is.na`](https://rdrr.io/r/base/NA.html)`(``pedigree``$``sire``)`` ``&`` `[`is.na`](https://rdrr.io/r/base/NA.html)`(``pedigree``$``dam``)``]`\
`groups`` ``<-`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"A"``, ``"B"``)``, length.out ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``founders``)``)`\
`A`` ``<-`` `[`makeA`](https://diogro.github.io/stanimal/reference/makeA.md)`(``pedigree``, Gamma ``=`` ``Gamma_groups``, groups ``=`` ``groups``)`

`groups` needs one label per founder, either in founder order or named
by founder ID.

[`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
passes both arguments through when it builds `A`:

\
`design`` ``<-`` `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``t1``, ``t2``)`` ``~`` ``sex``, ``dat``,`\
`                        pedigree ``=`` ``pedigree``, Gamma ``=`` ``Gamma_groups``,`\
`                        groups ``=`` ``groups``)`

Only founders with both parents unknown receive founder relationships.
An unknown parent of an individual that has one known parent is still
treated as an unrelated founder; add it explicitly to the pedigree and
assign a group if it belongs to the related base population. A genomic
relationship matrix among founders can be used as `Gamma`, but it
estimates realized rather than base-population relationships, so blend
or shrink it first. See
[`?makeA`](https://diogro.github.io/stanimal/reference/makeA.md) for
details and the [Legarra et
al. (2015)](https://doi.org/10.1534/genetics.115.177014) reference.

### Genomic relationship matrix

With marker genotypes instead of a pedigree,
[`genomic_relationship()`](https://diogro.github.io/stanimal/reference/genomic_relationship.md)
builds a VanRaden (2008) GRM to use as `A`:

\
`# M: individuals in rows, markers in columns, coded 0/1/2 (NA allowed)`\
`A`` ``<-`` `[`genomic_relationship`](https://diogro.github.io/stanimal/reference/genomic_relationship.md)`(``M``, blend ``=`` ``0.01``)`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``)`

Markers with low minor allele frequency (`maf`), too much missing data
(`max_missing`) or no variation are dropped, and missing genotypes are
set to their expected value. Fully missing markers are always excluded
from the GRM and its denominator, even with `max_missing = 1` and
supplied frequencies; a warning identifies those that would otherwise
pass the filters. Known base-population allele frequencies can be passed
with `p`. If there are fewer markers than individuals, or duplicated
genotypes, the GRM is singular; a small `blend` mixes in the identity to
make it positive definite.

### Phenotypic covariance only (P)

With no pedigree or genomic data,
[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
estimates the phenotypic covariance matrix `P`. It takes the same
arguments and priors as
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
(without `A`), and returns the same kind of object, with `P`, `corrP`,
`sigma_P` and `beta`. The likelihood is a single whitened triangular
solve, \\(O(NK^2 + K^3)\\), so it also scales to dozens of traits:

\
`fit`` ``<-`` `[`lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)`(``Y``, ``X``, lkj_prior ``=`` ``2``)`\
`fit``$``summary``(``"P"``)`

For many traits, the phenotypic covariance can instead use the same
sparse factor structure as the animal model:

\
`fit`` ``<-`` `[`lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)`(``Y``, ``X``, covariance_structure ``=`` ``"factor"``, n_factors ``=`` ``1``)`\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"P"``, ``"loadings"``, ``"factor_magnitude"``)``)`

`covariance_structure = "factor"` uses the regularized-horseshoe
loadings and `column_decay`, and `n_factors` falls back to a sublinear
default when it is omitted (here the two traits leave room for one
factor). The factor fit reports `loadings`, `factor_magnitude`,
`uniqueness` and `communality` in addition to `P`, `corrP` and
`sigma_P`. The [factor model for P
article](https://diogro.github.io/stanimal/articles/factor-phenotypic-covariance.html)
fits the full 35-trait mouse covariance matrix this way on the log-trait
scale, and checks the fitted `P` against the OLS residual covariance.

Keep the factors on the observed trait scale. Rotating first (for
instance to the size/shape scores of
[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md))
spreads every loading over all the traits, which removes the sparsity
the prior looks for and moves the low-rank structure into the rotation:
the score covariance is then almost diagonal, so the factor
decomposition is left weakly identified.

### Data scaling and back-transformed coefficients

All models standardize the response and divide continuous predictors by
their standard deviation (constant and 0/1 columns are not scaled) for
better sampling. Coefficients are back-transformed, so `beta` is in the
original units of `X` and `Y`, and the mean of the response is restored
through the design: onto an intercept column, or split across the
indicator columns of a factor when the intercept is dropped.

### Compilation cache

Models fit with cmdstanr are compiled once and the executable is reused
in later R sessions. The cache is in
`tools::R_user_dir("stanimal", "cache")` by default; change it with
`options(stanimal.cache_dir = "path")` or the `STANIMAL_CACHE_DIR`
environment variable. Use
[`stan_cache_dir()`](https://diogro.github.io/stanimal/reference/stan_cache.md)
to see the location, and run
[`stanimal_clear_cache()`](https://diogro.github.io/stanimal/reference/stan_cache.md)
after upgrading CmdStan.

### Other options

- `cmd_stan = FALSE` uses `rstan` instead of `cmdstanr`. Both engines
  are optional: without `cmdstanr` a fit falls back to `rstan` with a
  warning, and with neither installed it stops and says how to install
  one.
- `blend_A = TRUE` replaces `A` with `0.99 * A + 0.01 * I`.
- `model_file` runs a custom Stan file in place of the default model.
- Further arguments (`...`) are passed to the sampler, for example
  `refresh = 0`.

### Gibbs sampler

[`lmm_animal_gibbs()`](https://diogro.github.io/stanimal/reference/lmm_animal_gibbs.md)
is a single-chain Gibbs sampler for simulations and quick checks. Its
priors (inverse-Wishart) differ from those in
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md),
so their results are not interchangeable.

### Laplace approximation

[`lmm_animal_laplace()`](https://diogro.github.io/stanimal/reference/laplace.md)
and
[`lm_phen_cov_laplace()`](https://diogro.github.io/stanimal/reference/laplace.md)
fit the same models with a Laplace approximation (cmdstanr only). The
approximation is Gaussian at the mode on the unconstrained scale;
reported quantities transform draws from it, which are not posterior
samples. `fit$summary` has their means, standard deviations and median
absolute deviations. There are no MCMC convergence diagnostics, and
draw-based functions
([`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md),
[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md),
[`breeding_values()`](https://diogro.github.io/stanimal/reference/breeding_values.md),
[`posterior_predictive()`](https://diogro.github.io/stanimal/reference/posterior_predictive.md),
[`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md))
refuse the object. Skewed or multimodal posteriors can be poorly
approximated, particularly for variances and heritabilities: use this to
explore and confirm with the sampler. CmdStan warnings and failures are
reported, and nothing is retried. See the [Laplace approximation
article](https://diogro.github.io/stanimal/articles/laplace.html) for a
comparison.

## Documentation and examples

The package website,
[diogro.github.io/stanimal](https://diogro.github.io/stanimal/), has the
function reference and the vignettes, each comparing the posterior with
a simulated truth or with the data:
[univariate](https://diogro.github.io/stanimal/articles/univariate.html),
[multivariate](https://diogro.github.io/stanimal/articles/multivariate.html),
[real mouse
data](https://diogro.github.io/stanimal/articles/ratones.html), [sparse
factor
`G`](https://diogro.github.io/stanimal/articles/factor-model.html), [the
five covariance
structures](https://diogro.github.io/stanimal/articles/structure-comparison.html),
[incomplete
records](https://diogro.github.io/stanimal/articles/imputation.html),
[breeding
values](https://diogro.github.io/stanimal/articles/breeding-values.html),
[selection
gradients](https://diogro.github.io/stanimal/articles/selection-gradients.html),
[phenotypic
covariance](https://diogro.github.io/stanimal/articles/phenotypic-covariance.html),
[factor
`P`](https://diogro.github.io/stanimal/articles/factor-phenotypic-covariance.html),
[Laplace
approximation](https://diogro.github.io/stanimal/articles/laplace.html)
and [Gibbs
sampler](https://diogro.github.io/stanimal/articles/gibbs.html).
Installed, they are also available with `browseVignettes("stanimal")`.

The longer simulation studies are scripts in
[`examples/`](https://github.com/diogro/stanimal/tree/master/examples):
`multivariate_power_simulation.R` and the cross-package comparisons
`package_comparison.R` and `trait_comparison.R`; see
[`examples/README.md`](https://github.com/diogro/stanimal/blob/master/examples/README.md).

### A complete example

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`n_fam`` ``<-`` ``40``; ``fam_size`` ``<-`` ``10``; ``n`` ``<-`` ``n_fam`` ``*`` ``fam_size`\
`family`` ``<-`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_fam``)``, each ``=`` ``fam_size``)`\
`A`` ``<-`` `[`outer`](https://rdrr.io/r/base/outer.html)`(``family``, ``family``, ``"=="``)`` ``*`` ``0.5``   ``# half-sib families`\
[`diag`](https://rdrr.io/r/base/diag.html)`(``A``)`` ``<-`` ``1`\
\
`G`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1.0``, ``0.5``, ``0.5``, ``1.5``)``, ``2``)`\
`E`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1.0``, ``0.3``, ``0.3``, ``1.0``)``, ``2``)`\
`X`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``Intercept ``=`` ``1``, age ``=`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``, ``50``, ``10``)``, sex ``=`` `[`rbinom`](https://rdrr.io/r/stats/Binomial.html)`(``n``, ``1``, ``0.5``)``)`\
`B`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``0.1``, ``1``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``-``5``, ``0.05``, ``-``0.5``)``)`\
`Y`` ``<-`` ``X`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``B`` ``+`\
`  `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(``A``)``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``2``)``, ``n``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``G``)`` ``+`\
`  `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``2``)``, ``n``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``E``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``Y``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"t1"``, ``"t2"``)`\
\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``)`\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"G"``, ``"corrG"``, ``"h2"``)``)`\
[`rename_beta`](https://diogro.github.io/stanimal/reference/rename_beta.md)`(``fit``, ``"beta"``)`

## Notes

- The models assume one record per individual.
- Under development: the API may still change.

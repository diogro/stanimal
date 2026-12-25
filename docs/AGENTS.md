# Using stanimal — guide for agents

`stanimal` fits Bayesian quantitative-genetic models in Stan (CmdStan
via cmdstanr, with an rstan fallback). Covariances, standard deviations,
heritabilities and fixed effects are returned on the **original data
scale**, so they can be compared with the trait values directly. In
ordinary factor models, `loadings` and `communality`/`uniqueness` are on
the correlation scale; in shared-factor models they are on the
standardized response scale. `s_G` is on the standardized response
scale.

This file is the interface guide: what to call, what comes back, and how
to make the prior choices that the function signatures do not make for
you. It is written for anyone *using* the package. Worked examples live
in `README.md` and in the vignettes (`vignettes/`, rendered at
<https://diogro.github.io/stanimal/>); if you are changing the package
itself, read `DEVELOPMENT.md`.

## Quick decision table

| Goal | Call |
|----|----|
| One trait, heritability | `lmm_animal(y, X, A)` |
| Several traits, covariance structure | `lmm_animal(Y, X, A)` |
| Many traits, `G` needs to be sparse/low-rank | `lmm_animal(Y, X, A, genetic_structure = "factor")` |
| `G` and `E` should share the same latent factors | add `residual_structure = "shared_factor"` (needs `"factor"`) |
| No pedigree, only the phenotypic covariance | `lm_phen_cov(Y, X)` |
| Several traits, some values missing | pass the `NA`s straight in — see below |
| The completed data, for follow-up analyses | `imputed_data(fit)` |
| Phenotypic covariance of many traits | `lm_phen_cov(Y, X, covariance_structure = "factor")` |
| Build `Y`/`X` from a formula, with `A` | `animal_design(formula, data, pedigree = ...)` |
| Pedigree with related founders/metafounders | `makeA(pedigree, Gamma = , groups = )` |
| Markers instead of a pedigree | `genomic_relationship(M)` → pass as `A` |
| How many factors? | `suggest_n_factors(Y, X)` + `scree_eigenvalues(Y, X)` |
| Which of two models fits better? | `loo::loo_compare(fit_loo(a), fit_loo(b))` (a size-shape fit takes `fit_loo(b, transform = ss)`) |
| Quick approximate fit (no draws-based tools) | `lmm_animal_laplace(Y, X, A)` / `lm_phen_cov_laplace(Y)` |
| Does the model reproduce the data? | `posterior_predictive(fit)` |
| Each individual’s breeding value | `breeding_values(fit)` |
| Many correlated traits on one size gradient | `lmm_animal(Y, X, A)`, the default; check it against `correlation_prior = "size"` |
| Size and shape themselves are of interest | [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md), `lmm_animal(ss$scores, X, A, prior_basis = "traits")`, then [`back_transform()`](https://diogro.github.io/stanimal/reference/back_transform.md) — but only around an **unstructured** model, see the anti-patterns |

`A` is the third positional argument of
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md),
so `lmm_animal(Y, X, A)`.

## The interface

\
[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, X ``=`` ``NULL``, ``A``, lkj_prior ``=`` ``2``, beta_prior ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``)``,`\
`           iter ``=`` ``3000``, warmup ``=`` `[`floor`](https://rdrr.io/r/base/Round.html)`(``iter``/``2``)``, chains ``=`` ``4``, cores ``=`` ``chains``,`\
`           model_file ``=`` ``NULL``, control ``=`` ``NULL``,`\
`           cmd_stan ``=`` ``TRUE``, blend_A ``=`` ``FALSE``,`\
`           residual_structure ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"unstructured"``, ``"diagonal"``, ``"shared_factor"``)``,`\
`           genetic_structure ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"unstructured"``, ``"factor"``)``, n_factors ``=`` ``NULL``,`\
`           hs_global_scale ``=`` ``1``, hs_slab_scale ``=`` ``1``, column_decay ``=`` ``0.8``,`\
`           eigen_A ``=`` ``NULL``,`\
`           correlation_prior ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lkj"``, ``"size"``)``,`\
`           prior_basis ``=`` ``"phenotypic"``, ``...``)`\
\
[`lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)`(``Y``, X ``=`` ``NULL``, lkj_prior ``=`` ``2``, iter ``=`` ``3000``, warmup ``=`` `[`floor`](https://rdrr.io/r/base/Round.html)`(``iter``/``2``)``,`\
`            chains ``=`` ``4``, cores ``=`` ``chains``, control ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``adapt_delta ``=`` ``0.9``)``,`\
`            cmd_stan ``=`` ``TRUE``, model_file ``=`` ``NULL``,`\
`            covariance_structure ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"unstructured"``, ``"factor"``)``, n_factors ``=`` ``NULL``,`\
`            hs_global_scale ``=`` ``1``, hs_slab_scale ``=`` ``1``, column_decay ``=`` ``0.8``, ``...``)`\
\
[`lmm_animal_gibbs`](https://diogro.github.io/stanimal/reference/lmm_animal_gibbs.md)`(``Y``, X ``=`` ``NULL``, ``A``, iter ``=`` ``1000``, warmup ``=`` `[`floor`](https://rdrr.io/r/base/Round.html)`(``iter``/``2``)``, thin ``=`` ``1``,`\
`                 V ``=`` ``NULL``, nu ``=`` ``NULL``)`

`Y` is a numeric matrix (individuals × traits) or a vector; `X` defaults
to an intercept; `A` is a symmetric positive-definite relationship
matrix whose rows are matched to `Y` by name when both have names. `A`
is decomposed once per fit (`eigen(A)`, the `O(N^3)` step); when fitting
many models on the same `A`, pass
`eigen_A = list(Q = e$vectors, lambda = e$values)` with
`e <- eigen(A, symmetric = TRUE)` to do it once.

`control = NULL` means `adapt_delta = 0.9` for
`genetic_structure = "factor"` with an unstructured or diagonal
residual, and 0.99 for everything else (univariate, unstructured `G`,
shared factor), which diverge at 0.9. A `control` list you pass replaces
that default entirely, so include `adapt_delta` in it if you set any
other control.

### The relationship matrix enters through its eigendecomposition (since 0.8.0)

The animal models never decompose `A` in Stan any more:
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
computes `eigen(A)` once per fit in R (in Stan’s ascending order) and
passes `Q` and `lambda` as data. What that means in practice:

- **Fitting many models on one `A`** — trait subsets, bootstrap
  replicates, prior sensitivity runs — decompose it once and pass
  `eigen_A` to every fit. At N = 4000 that removes about a minute of
  setup from each fit.
- **Speed follows R’s BLAS.** With the reference LAPACK a large single
  fit is slightly slower than before (~6% of wall clock at N = 4000);
  with OpenBLAS, MKL or Accelerate it is faster. `eigen_A` also accepts
  a decomposition from any other solver (e.g. `torch::linalg_eigh()` on
  a GPU).
- **`eigen_A` is checked, not trusted**: a mismatched or non-orthonormal
  pair is an error before anything is fitted. Pass the decomposition of
  `A` in the row order you pass `A`; reordering by name and `blend_A`
  are applied for you.
- **The model did not change.** Same likelihood, same priors, and in the
  tests draw-for-draw identical fits to 0.7.x. With repeated eigenvalues
  in `A` (common for pedigrees) the basis within an eigenspace may
  differ from 0.7.x’s, so a fixed seed can give a different trajectory
  to the same posterior. The model’s `log_lik` terms still refer to
  records in the (ascending) eigenbasis of `A`;
  [`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
  no longer uses them by default (see Model comparison).
- A custom `model_file` written for 0.7.x that declares `A` keeps
  working: it receives `A` as well as `Q` and `lambda`. `...` is
  forwarded to the sampler, so `seed`, `refresh`, `init` and
  `show_messages` work there.

Both model functions return a `CmdStanMCMC` (or an `stanfit` with
`cmd_stan = FALSE`). A fit records the configuration it ran with, and
the two functions record different things:

- [`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md):
  `genetic_structure`, `residual_structure`, `n_factors` (factor fits),
  `lkj_prior`, `beta_prior`, `correlation_prior`, `prior_basis`.
- [`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md):
  `covariance_structure`, `n_factors` (factor fits), `lkj_prior`,
  `column_decay`.
- Both: `x_names`, `y_names`, and `custom_model` (TRUE when `model_file`
  was used). A custom file can use any prior, so nothing about the prior
  can be recovered from those attributes.

### What each configuration reports

| fit | quantities |
|----|----|
| univariate | `sigma_G`, `sigma_E`, `h2`, `beta`, `log_lik` |
| multivariate, unstructured | `G`, `E`, `P`, `corrG`, `sigma_G`, `sigma_E`, `h2`, `beta`, `log_lik` |
| `correlation_prior = "size"` | unstructured + `rho_G`, `rho_E`, `sigma_size_G`, `sigma_size_E`, `size_loadings_G`, `size_loadings_E`, `integration_G`, `integration_E` |
| factor `G` | \+ `loadings`, `uniqueness`, `communality`, `factor_magnitude`, `s_G` |
| shared factor | \+ `loadings`, `uniqueness`, `communality`, `factor_magnitude`, `factor_heritability`, `genetic_uniqueness`, `residual_uniqueness` |
| [`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md) | `P`, `corrP`, `sigma_P`, `beta`, `log_lik` (+ `loadings`, `uniqueness`, `communality`, `factor_magnitude` for `"factor"`) |

`h2` exists only for animal fits. Every model reports `log_lik`, one
term per record. For complete animal responses the terms sum to the
joint log density, but refer to records in the eigenbasis of `A`, not
generally to individuals. Incomplete animal fits instead use
completed-data densities.
[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
does not use these animal terms by default; it computes one term per
individual after the fit (see Model comparison).

### Reading the draws

\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"G"``, ``"h2"``)``)``          ``# raw variables, tidy data frame`\
[`fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.md)`(``fit``)``                     ``# list of arrays: traits first, draws last`\
[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"G"``)``               ``# posterior mean as a named matrix`\
[`draws_quantile`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"corrG"``)``       ``# 2.5% and 97.5% as a 3-d array`\
[`rename_beta`](https://diogro.github.io/stanimal/reference/rename_beta.md)`(``fit``)``                   ``# beta named after the columns of X`

For a fit of size/shape scores,
`to_draws_list(back_transform(fit, transform))` returns one posterior
draws matrix per back-transformed quantity; `transform` is the
corresponding
[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
object.

[`draws_mean()`](https://diogro.github.io/stanimal/reference/draws_mean.md)/[`draws_quantile()`](https://diogro.github.io/stanimal/reference/draws_mean.md)
take `parameter = NULL` for everything, and a `traits` argument to
relabel. Factor extras keep their natural shape: `loadings` is **trait ×
factor × draw**, and `factor_magnitude` and `factor_heritability` are
**factor × draw**.

## Incomplete trait records

Put the `NA`s in `Y` and fit. Nothing is dropped: a row survives if it
has at least one observed trait, and the missing values are handled by
the likelihood. Every trait needs at least two observed values, since it
has to be standardized.

The two engines do it differently, for a reason that matters when
reading output.

- **[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
  — per pattern.** Without relatedness the records are independent, so a
  row’s missing values can be integrated out analytically: its density
  is the normal on the observed subvector, with the matching submatrix
  of `P`. Rows are grouped by which traits they observe (a *pattern*),
  one Cholesky per pattern, no extra parameters. A row with nothing
  observed carries no likelihood and is an error.
- **[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
  — imputation parameters.** With relatedness a gap is informed by every
  relative’s observed traits, so the marginal does not factorize over
  rows and there is no cheap per-pattern factor. The gaps become
  parameters (`Y_mis`, on the standardized response scale) with a flat
  prior, which makes the posterior over `G`, `E` and `beta` the exact
  marginal over the observed data.

Either way the completed data come out through `imputed_data(fit)`, not
from the raw draws: `fit$draws("Y_mis")` is on the standardized scale
and carries no key to which individual and trait each value belongs to.
[`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md)
returns individuals by traits by draws with the gaps filled on the
response scale, and draws the phenotypic model’s gaps from their
conditional distribution, since that model has no gap parameters to
report. These are multiple imputations: do not collapse them to one
filled-in matrix and treat it as data.

Practical consequences:

- [`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
  has one parameter per gap. That is fine at a few hundred gaps and
  noticeable at tens of thousands;
  [`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
  adds none.
- A fully missing record is allowed for
  [`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
  (its relatives inform it) but not for
  [`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md).
- Drop rows with missing *predictors*:
  [`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
  still does that, since a row with an unknown fixed effect cannot be
  placed in the design. Missing responses are kept.
- `residual_structure = "diagonal"` with a small sample and many gaps is
  weakly identified and can mix badly. Use `"unstructured"` (the
  default) when gaps are present.
- The gap parameters are latent, so a high `Rhat` on `Y_mis` says little
  on its own; judge convergence on `G`, `E`, `P` and `h2` as usual.

Before the traits reach a model they may pass through something else,
and those take gaps too:

- [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
  completes the response first, because neither size (a mean of the
  traits) nor shape (a difference between them) is defined for a row
  with a gap. The completion is a maximum-likelihood multivariate normal
  (EM), and a gap becomes its conditional mean given the traits that
  individual has. The object records `gaps` and `scores_sd`, the latter
  being the standard deviation of each completed score: it is `0` for
  rows that were fully measured, and it is the reason a score should not
  be compared across individuals without it.
- The default requests `ncol(Y) - 1` shape axes. If the centered
  completed shape data have insufficient numerical rank, set `n_shape`
  to at most the reported rank; no more than
  `min(nrow(Y) - 1, ncol(Y) - 1)` axes can vary.
- EM errors if it does not converge or its covariance is singular.
  [`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
  still returns the design but warns if the PC diagnostic cannot be
  computed.
- This is *point* completion, unlike
  [`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md).
  The scores are then passed to a model that treats them as data, so the
  uncertainty in `scores_sd` does not reach that model’s posterior. Say
  so if asked why the intervals from a fit on completed scores look
  narrow.
- [`pc1_variance_share()`](https://diogro.github.io/stanimal/reference/pc1_variance_share.md)
  and
  [`plot_G_ellipses()`](https://diogro.github.io/stanimal/reference/plot_G_ellipses.md)
  take gaps as well: the share comes from the same EM covariance, and a
  panel of the ellipse plot draws only the individuals that have both of
  its traits.
  [`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
  keeps a response with gaps and warns about the dominant component from
  the incomplete data rather than from the complete rows only.

## Model comparison and predictive checks

[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
leaves out one individual at a time, for every built-in model and with
or without missing traits.

\
[`fit_loo`](https://diogro.github.io/stanimal/reference/fit_loo.md)`(``fit``)``                                   ``# PSIS-LOO`\
`loo``::`[`loo`](https://mc-stan.org/loo/reference/loo.html)`(``fit``)``                                  ``# same thing, via the method`\
`loo``::`[`loo_compare`](https://mc-stan.org/loo/reference/loo_compare.html)`(`[`fit_loo`](https://diogro.github.io/stanimal/reference/fit_loo.md)`(``a``)``, `[`fit_loo`](https://diogro.github.io/stanimal/reference/fit_loo.md)`(``b``)``)``       ``# differences in ELPD`\
[`posterior_predictive`](https://diogro.github.io/stanimal/reference/posterior_predictive.md)`(``fit``)``                      ``# replicates of the response`

- [`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
  hands pointwise terms to
  [`loo::loo`](https://mc-stan.org/loo/reference/loo.html), with the
  chain structure kept so the effective-sample-size correction works.
  `criterion = "waic"` gives WAIC instead. It needs the `loo` package (a
  Suggests).
- **Animal fits: one term per individual (`unit = "individual"`, the
  default).** Relatives share breeding values, so the model does not
  factorize over animals. The term for animal `i` is the density of its
  observed traits given every other animal, computed after the fit from
  the draws of `G`, `E`, `beta` and, with gaps, `Y_mis` (non-factorized
  LOO, Bürkner, Gabry & Vehtari 2021). The animal’s own gaps are
  integrated out; the other animals’ gaps are conditioned on at their
  sampled values, which keeps the importance sampling exact. An animal
  with nothing observed has no term. `attr(result, "units")` names the
  animal of each term, so a high Pareto k can be traced.
- Cost: one `eigen(A)` (pass `eigen_A` to skip it) plus two `N x N` by
  `N x K` products per draw. About 45 s for 505 animals, 12 traits and
  8,000 draws; gaps add a little.
- `unit = "record"` uses the model’s own `log_lik` instead: one term per
  record rotated by the eigenvectors of `A`, which is not one animal. It
  is refused for responses with gaps, whose `log_lik` uses imputed
  values.
- Phenotypic fits already have one term per individual, with gaps
  integrated out, and use them directly.
- Compare fits to the same response values, observations and
  missingness, with the same `unit`. Individual-level terms assume the
  built-in likelihood and are refused for a custom `model_file`. Bare
  matrices and older fits without response metadata fall back to their
  `log_lik` with a warning. Passing extracted draws directly to
  [`loo::loo()`](https://mc-stan.org/loo/reference/loo.html) or
  [`loo::waic()`](https://mc-stan.org/loo/reference/waic.html) bypasses
  the checks.
- The terms are the density of the *standardized* response, so the
  absolute ELPD carries a constant that depends on the data. It cancels
  between fits to the same response, which is what `loo_compare()` uses.
- **Raw traits against size and shape scores.** A fit to
  [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
  scores is a fit to a linear map of the traits, so its terms can be
  moved to the trait scale:
  `loo_compare(fit_loo(raw), fit_loo(ss_fit, transform = ss))`. The
  shift is one constant (the Jacobian of the map and the change of
  standardization), exact for a complete response with every shape axis
  kept, and refused otherwise. Without `transform` the two are densities
  of different responses and must not be compared.
- Check `fit_loo(fit)$diagnostics$pareto_k` before trusting a
  comparison. With a few dozen individuals, k above 0.7 is common and
  `loo` says so itself; the fix is a longer run or reading the
  comparison as indicative.
- [`posterior_predictive()`](https://diogro.github.io/stanimal/reference/posterior_predictive.md)
  is the individual-level check: it simulates the response from each of
  `ndraws` posterior draws using the reported `G`, `E` (animal) or `P`
  (phenotypic). [`print()`](https://rdrr.io/r/base/print.html) shows the
  observed trait means, standard deviations and pairwise correlations
  against the replicate distributions, with a posterior predictive `p`.
  Extremes can flag discrepancies, but the `p` is not generally uniform
  under a correct model and a middling value does not establish a good
  fit. Summaries use matching observed-entry masks.

## Breeding values

The animal fit integrates `u` out, so the fit reports `h2` but not what
any individual’s additive value is.
[`breeding_values()`](https://diogro.github.io/stanimal/reference/breeding_values.md)
post-processes the fit:

\
`ebv`` ``<-`` `[`breeding_values`](https://diogro.github.io/stanimal/reference/breeding_values.md)`(``fit``)`\
`ebv``$``values``        ``# individuals x traits, response scale`\
`                   ``# deviations from the fixed effects`\
`ebv``$``se``            ``# conditional SD, at the posterior means of G, E and beta`\
`ebv``$``reliability``   ``# 1 - Var(u | observed y) / (A_nn G_kk), in [0, 1]`

- It is the conditional mean `(A ⊗ G) V^-1 (y - X beta)` with
  `V = A ⊗ G + I ⊗ E`, evaluated at the **posterior means** of `G`, `E`
  and `beta`. That is empirical Bayes: uncertainty in the covariance
  parameters is not propagated, and `se` is conditional on them. It is
  not a posterior of `u`.
- It needs the `stanimal_data` attribute both fitters attach.
  [`lmm_animal_gibbs()`](https://diogro.github.io/stanimal/reference/lmm_animal_gibbs.md)
  and
  [`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
  fits do not have one, so they are refused rather than silently given a
  different `A`.
- Missing traits are fine: the gaps are replaced by their posterior mean
  from
  [`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md)
  for the point prediction. It is exact for a conditional gap mean at
  fixed plug-in parameters, but these imputations use varying posterior
  draws, so their mean is only an approximation to that quantity. SE and
  reliability condition on the observed entries and include gap
  uncertainty at fixed plug-in parameters, not covariance-parameter
  uncertainty.
- Use it as a check as well as an output: with `A = I` the prediction
  reduces to shrinking each individual’s own residual by `G (G + E)^-1`,
  and a prediction that is not correlated with a simulated `u` means the
  fit, not the prediction, is wrong.
- `se = FALSE` skips the conditional variance. With `m` missing entries
  the SE calculation forms and factorizes a dense `m` by `m` matrix.

## Choosing the model

**Univariate vs multivariate.** `lmm_animal(y, X, A)` estimates a single
variance ratio. Every model puts `beta_prior` on a heritability: on the
heritability of the univariate model, on the common heritability of the
basis axes in the default unstructured model (see **Prior basis**), on
the trait heritabilities of the unstructured model with
`prior_basis = "traits"` and of the ordinary factor model, and on the
factor heritabilities of the shared-factor model. The default Beta(1, 1)
is flat, so change it only when you have a real prior belief about the
heritability itself.

**Residual structure.** `"unstructured"` (default) is a full `E`.
`"diagonal"` assumes independent residuals, which pushes environmental
covariance into `G` and inflates `h2` — the docs warn about this, so
prefer `"unstructured"` unless the design really has independent errors.
`"shared_factor"` is a different model, not a relaxation: the same
latent factors drive `G` and `E`, and each factor gets a heritability.

**Prior basis.** The unstructured model with the LKJ prior places its
priors on the principal axes of the residual phenotypic covariance by
default (`prior_basis = "phenotypic"`): `G = T G_b T'` and
`E = T E_b T'`, with the scale and LKJ priors on `G_b` and `E_b`, so
they shrink `G` toward the shape of `P` and not toward uncorrelated
traits. The axis heritabilities `h2_basis` are pooled,
`logit(h2_basis) = logit(h2_common) + tau_h2 z`, with `beta_prior` on
`h2_common` and `tau_h2 ~ half-normal(0, 0.5)`. At `tau_h2 = 0`, `G` is
proportional to `P`. The likelihood stays on the traits, so
[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md),
incomplete records and every reported quantity are unchanged and fits in
different bases are compared directly. In ten replicates of seven
simulated scenarios with 12 traits it recovered `G` where the
trait-basis LKJ prior shrank it (traits sharing a size axis, relative
error 0.018 against 0.83 with 600 individuals), matched or slightly
improved on it where there was no such axis, and converged in every fit.
Its known costs are a slightly worse `G` when heritabilities are low
(about 0.1), and mean heritabilities overestimated by about 0.1 with 150
individuals. `prior_basis = "traits"` is the default of versions up to
0.9.1: LKJ and an independent beta prior on each trait heritability.
With traits that share a size axis it shrinks the genetic correlations
and heritabilities to about half their true values and often fails to
converge at small samples. It is the prior to use for fits to
[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
scores: there the default would shrink a difference in heritability
between size and shape. The basis is defined only for unstructured `G`
and `E` with `correlation_prior = "lkj"`, at least two traits and no
`model_file`. Every other model keeps its priors on the traits, silently
when `prior_basis` is not given and with an error when a rotated basis
is asked for by name.
[`lmm_animal_laplace()`](https://diogro.github.io/stanimal/reference/laplace.md)
follows the same rule. The Stan file is generated: edit
`tools/make_basis_models.py`, not `animalModelGH2Basis.stan`.

**Correlation prior.** With many traits of one structure, the true
correlations are large and share a size axis, and an LKJ prior on the
traits pulls all of them toward zero. The default prior basis removes
most of that bias, so use `correlation_prior = "size"` as a check on the
default, not as a replacement for it. In 420 simulated data sets the two
gave nearly the same genetic correlations where the default was right,
and moved apart where the data were weak or where `G` had a size axis
that `E` lacked. The difference flags a risky situation; within one
situation it does not say how wrong a particular fit is. Do not use
`prior_basis = "traits"` as the check: it disagrees with the default
most where the default is right. Do not choose the size prior because
individuals are few. With 150 individuals it was more accurate in one
scenario of 12 strongly integrated traits (relative error of `G` 0.066
against 0.22, ten replicates), but at heritabilities of 0.05 to 0.1 it
had the largest error of five priors, and it estimated a true
heritability of 0.05 as 0.20 to 0.24, so its own estimate cannot tell
you which case you are in. It writes each correlation matrix as one
dense size factor plus an LKJ remainder, `D (l l' + R) D`, with loadings
`l_k = mu + sigma z_k` pooled around a mean loading that the data
estimate (`rho = mu^2 / (1 + mu^2) ~ Beta(1, 1)`,
`sigma ~ half-normal(0, 1)`). It is a prior on where the correlations
shrink to, not a rank reduction. Without a size axis it estimates a
small `rho` and loses no accuracy against LKJ on the traits in the
simulations, only speed. It needs an unstructured `G`. Sampling is about
three times slower than LKJ. Read `integration_G` (relative eigenvalue
variance of `corrG`, 0 to 1) and `size_loadings_G` like any other
parameter: neither depends on an orientation. Against
[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md):
both remove the trait-basis LKJ bias; the size prior keeps the raw
traits, so
[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md)
compares it with any other raw-trait fit directly.

**[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)**
is the same machinery without genetics: use it for the phenotypic
covariance, for fixed-effect-adjusted trait covariance, or as a fast
sanity check before an animal model. Its `P` is the **residual**
covariance, not the marginal covariance of `Y`.

**[`lmm_animal_laplace()`](https://diogro.github.io/stanimal/reference/laplace.md)
/
[`lm_phen_cov_laplace()`](https://diogro.github.io/stanimal/reference/laplace.md)**
fit the same models by a Laplace approximation (cmdstanr only): a
Gaussian at the mode on the unconstrained scale, transformed to reported
quantities, not a posterior sample. The result has `$summary` (mean, sd,
mad) and `$draws`, no MCMC convergence diagnostics, and the draw-based
tools
([`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md),
[`fit_loo()`](https://diogro.github.io/stanimal/reference/fit_loo.md),
[`breeding_values()`](https://diogro.github.io/stanimal/reference/breeding_values.md),
[`posterior_predictive()`](https://diogro.github.io/stanimal/reference/posterior_predictive.md),
[`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md))
refuse it. Standard deviations of variances and heritabilities are the
least reliable entries; use it to explore, then confirm with the
sampler. Arguments in `...` are ignored (with a warning). CmdStan
warnings and failures are surfaced without automatic retries; the seed
is recorded in the result. See
[`vignette("laplace", package = "stanimal")`](https://diogro.github.io/stanimal/articles/laplace.md)
for a sampler comparison.

**[`lmm_animal_gibbs()`](https://diogro.github.io/stanimal/reference/lmm_animal_gibbs.md)**
is a convenience single-chain sampler with inverse-Wishart priors. It
does **not** reproduce
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md);
use it for comparison or teaching, not as a drop-in. The prior on `G`
and on `E` has scale matrix `nu * V` on the scale of `Y` (defaults
`diag(K) / 2` and `K + 1`), so scale the traits first or set `V`.

## Prior choices, hardest first

### 1. `n_factors` — the identification decision

`n_factors` decides how many latent directions exist. Too few underfit
the covariance; too many split one direction across columns and make the
factor summaries multimodal.

- Leaving it `NULL` uses `min(K - 1, max(2, floor(sqrt(K))), 20)` and
  **warns**, because that fallback only sees the number of traits.
- `suggest_n_factors(Y, X)` runs parallel analysis on the residual
  correlation and returns an **upper bound**, not a target. On the
  package’s mouse data it keeps 7 dimensions while only 2 are
  identifiable: the 7th clears its cutoff by 0.003 and the first two
  carry 28% and 11% of the variance.
- Read the scree
  ([`scree_eigenvalues()`](https://diogro.github.io/stanimal/reference/scree_eigenvalues.md),
  [`plot.scree()`](https://diogro.github.io/stanimal/reference/plot.scree.md))
  and stop where the eigenvalues flatten. That is the number of factors
  you can interpret.
- The factors a low-rank model can recover are also bounded: a rank-`k`
  structure cannot reproduce every pairwise correlation. Judge `P`
  against the best rank-`k` approximation, not against zero.

### 2. `column_decay` — the label symmetry

`column_decay` multiplies the prior standard deviation of column `m` by
`column_decay^(m - 1)`. It is the only thing ordering the columns.

- Default `0.8` is mild. `1` means the columns are exchangeable a priori
  and their labels swap between chains.
- **Few factors need more decay than many.** Two columns of comparable
  size needed `0.5` to separate (magnitudes 7.8 / 5.0, `Rhat` 1.0) where
  `0.8` left them at 6.0 / 6.7 with `Rhat` 1.5. But `0.5^(m-1)` shrinks
  a fifth column to a sixteenth of the first, which is wrong for a
  genuinely many-factor model.

### 3. `hs_global_scale`, `hs_slab_scale` — the loading shrinkage

Regularized horseshoe (Piironen & Vehtari 2017). The slab limits loading
prior standard deviations, not realized loadings. For ordinary factor G
and P, communality is `q / (1 + q)`, where `q` is the random sum of
squared raw loadings after shrinkage. Its prior depends on both scales,
the local scales, factor count and decay, not on the slab alone. The
shared-factor model does not row-normalize its loadings and its
communality is on the standardized response scale. See the reproducible
prior simulation in `README.md`; report all the prior settings when data
are weak.

### 4. `lkj_prior` and `beta_prior`

`lkj_prior` (default 2) is used for multivariate unstructured `G` (also
with diagonal `E`) and unstructured `E` (also with factor `G`). It is
ignored for factor `G` with diagonal `E`, shared-factor and univariate
models. LKJ(1) is uniform over correlation matrices, not individual
correlations; their marginals concentrate near zero as the number of
traits increases.

`beta_prior` (default `c(1, 1)`) is the prior on h2 for the univariate
model, on the common axis heritability `h2_common` for the default
unstructured model, on the trait heritabilities for the unstructured
model with `prior_basis = "traits"` and the ordinary factor model, and
on the factor heritabilities for `residual_structure = "shared_factor"`.
Both priors are validated **even when the configuration does not use
them**, and supplying an unused one warns instead of erroring. Do not
read a warning about an unused prior as a failure.

The univariate, unstructured and ordinary factor models write the
genetic and residual scales as `s_G = sqrt(h2) s_P` and
`s_E = sqrt(1 - h2) s_P`, so `beta_prior` is on `h2` and `s_P` is the
free scale. Versions up to 0.9.1 could instead put independent
half-normals on `s_G` and `s_E` (`parametrization = "variance"`, then
the default), which, because the response is standardized and
`s_G^2 + s_E^2` is therefore the phenotypic variance, is a prior on a
circle. The density that induces on h2 is `1 / sqrt(h2 (1 - h2))`: about
14% of prior mass below 0.05, 14% above 0.95, and a moderate
heritability the least likely answer a priori. That option and its
argument were removed, so a call that passes `parametrization` now fails
as an unknown argument, and results from older versions can differ from
a refit for this reason alone.

### 5. What is actually identified

| quantity | depends on the orientation? |
|----|----|
| `G`, `E`, `P`, `corrG`, `corrP`, `sigma_G`, `sigma_E`, `h2` | no |
| `communality`, `uniqueness` | no |
| `s_G` (every multivariate fit except the shared-factor one) | no — it is each trait’s genetic SD on the standardized response scale, and `communality + uniqueness = 1` makes it `sqrt(G_kk) / y_sd[k]` in a factor fit |
| `loadings`, `factor_magnitude` | **yes.** In the ordinary factor model the likelihood depends on the loadings only through `ΛΛ'`, so it is flat along every rotation and only the prior picks a point |
| `factor_heritability` | **partly.** The shared-factor likelihood is invariant to sign flips and column permutations, not to general rotations |

Two solutions with the same `G` can differ by a rotation, a sign flip or
a permutation of the columns. So a high `Rhat` on
`loadings`/`factor_magnitude` with clean `G`/`communality` is an
orientation that moved, not a broken fit. A high `Rhat` on `communality`
**is** a real problem: it means genuinely different decompositions were
visited, so reduce `n_factors`.

**Sign flips are handled for you.**
[`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md)
— and therefore
[`draws_mean()`](https://diogro.github.io/stanimal/reference/draws_mean.md)
and
[`draws_quantile()`](https://diogro.github.io/stanimal/reference/draws_mean.md)
— flips each draw so that the trait with the largest mean absolute
loading on a factor is positive, chosen once over the whole posterior.
Without that, a chain that visited both orientations averages to zero
and the factor silently disappears from a mean or a heatmap.
`fit$draws("loadings")` is still the raw, unaligned output. Signs are
the only thing repaired: a permutation of the columns, or a genuine
rotation between draws, is not, which is why those are judged on `G` and
`communality`.

Triage when a factor fit looks bad, in order: check `P`/`G` and
`communality` `Rhat` → if those are clean, ignore the loadings → if not,
lower `n_factors` → then lower `column_decay`.

### 6. Checking a prior

\
[`plot_prior_posterior`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)`(``fit``)``   ``# compares with the prior the fit recorded`\
[`animal_prior_draws`](https://diogro.github.io/stanimal/reference/animal_prior_draws.md)`(``3``)``       ``# standalone prior simulator for the unstructured model`

Both
[`plot_prior_posterior()`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)
and
[`plot_forest()`](https://diogro.github.io/stanimal/reference/plot_prior_posterior.md)
reconstruct the prior for unstructured (including
`correlation_prior = "size"`) and ordinary factor-G animal fits with
complete recorded metadata;
`animal_prior_draws(k, correlation_prior = "size")` simulates the size
prior on its own. A fit with a rotated basis, the default, is compared
with the prior of that basis
(`animal_prior_draws(k, prior_basis = attr(fit, "prior_basis"))`), which
depends on the data through the basis. For factor G, they simulate the
fitted horseshoe and column decay; `lkj_prior` does not set genetic
correlations. Shared-factor or custom fits, bare draws and older fits
missing metadata need explicit `prior` draws in the format returned by
[`animal_prior_draws()`](https://diogro.github.io/stanimal/reference/animal_prior_draws.md),
with matching trait names and parameter types; the caller must ensure
the distribution is the model’s prior. Supplying a different `lkj_prior`
warns. For example, for bare draws from a known unstructured variance
model, use `trait_names = c("a", "b")` and
`prior = animal_prior_draws(2, trait_names = c("a", "b"))`. For factor
models, simulation with `random_covariance(method = "factor")` builds a
known covariance, and recovery of `G`/`P` can be scored directly.

## Anti-patterns

- **Do not fit a factor model on a rotated basis.** After
  [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
  every loading is a dense mixture, so the sparsity prior has nothing to
  shrink and the low-rank structure sits in the rotation instead of in
  the model.
- **Do not read `factor_magnitude` as “importance”** unless the
  orientation is pinned by `column_decay`.
- **Do not compare covariances with an absolute RMSE.** Entries can be
  ~1e-3, so a small absolute number can be a large relative error. Use
  the correlation scale and a relative error.
- **Do not assume `P` is the marginal covariance.** It is the covariance
  of the residuals after `X`.
- **Do not assume chains share a start.** Each chain draws its own
  start, uniform on (-1, 1) on the unconstrained scale (`init = 1`,
  narrower than the engines’ (-2, 2), which stalls correlation factors
  over many traits). Pass `init` if you need reproducibility at a
  specific point.

## Where to look next

- `README.md` — the full narrative, worked examples, and the mathematics
  of each model.
- The vignettes — worked analyses of every model, comparing the
  posterior with a simulated truth or the data:
  `browseVignettes("stanimal")`, or the articles at
  <https://diogro.github.io/stanimal/>. The sources are
  `vignettes/*.Rmd.orig`.
- `examples/` — the long simulation studies and cross-package
  comparisons.
- [`?lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md),
  [`?lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md),
  [`?size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md),
  [`?makeA`](https://diogro.github.io/stanimal/reference/makeA.md) —
  argument-level detail.
- `DEVELOPMENT.md` — **only if you are changing stanimal itself**:
  repository layout, build and test commands, and the packaging
  conventions.

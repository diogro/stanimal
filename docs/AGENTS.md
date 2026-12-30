# Using stanimal — guide for agents

`stanimal` fits Bayesian quantitative-genetic models in Stan (CmdStan
via `cmdstanr`, with an `rstan` fallback). Covariances, standard
deviations, heritabilities and fixed effects are returned on the
**original data scale**. In ordinary factor models, `loadings`,
`communality` and `uniqueness` are on the correlation scale; in
shared-factor models they are on the standardized response scale. `s_G`
is on the standardized response scale.

This file is the interface guide for *using* the package. Worked
examples live in `README.md` and `vignettes/`
(<https://diogro.github.io/stanimal/>); if you are changing the package
itself, read `DEVELOPMENT.md`.

## Quick decision table

| Goal | Call |
|----|----|
| One trait, heritability | `lmm_animal(y, X, A)` |
| Several traits, covariance structure | `lmm_animal(Y, X, A)` |
| Many traits, sparse/low-rank `G` | `lmm_animal(Y, X, A, genetic_structure = "factor")` |
| `G` and `E` share latent factors | add `residual_structure = "shared_factor"` (needs `"factor"`) |
| No pedigree, phenotypic covariance | `lm_phen_cov(Y, X)` (or `covariance_structure = "factor"`) |
| Incomplete trait records | pass `NA`s straight in; retrieve completed draws via `imputed_data(fit)` |
| Build `Y`/`X`/`A` from a formula | `animal_design(formula, data, pedigree = ...)` |
| Pedigree with related founders | `makeA(pedigree, Gamma = , groups = )` |
| Markers instead of a pedigree | `genomic_relationship(M)` → pass as `A` |
| How many factors? | `suggest_n_factors(Y, X)` + `scree_eigenvalues(Y, X)` |
| Compare models | `loo::loo_compare(fit_loo(a), fit_loo(b))` (`transform = ss` for size-shape fits) |
| REML point estimates, no priors | `lmm_animal_reml(Y, X, A)` |
| Fast approximate fit | `lmm_animal_laplace(Y, X, A)` / `lm_phen_cov_laplace(Y)` |
| Predictive check / breeding values | `posterior_predictive(fit)` / `breeding_values(fit)` |
| Visualize correlations / prior check | `plot_corr(draws_mean(fit, "corrG"))` / `plot_prior_posterior(fit)` |
| Integrated traits on a size axis | `lmm_animal(Y, X, A)` (default); test proportionality via [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md) + `prior_basis = "traits"` (`N >= 300`) or `correlation_prior = "size"` (`N ~ 150`) |
| Size and shape of direct interest | [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md), `lmm_animal(ss$scores, X, A, prior_basis = "traits")`, then [`back_transform()`](https://diogro.github.io/stanimal/reference/back_transform.md) (unstructured only) |

## The interface

``` r

lmm_animal(Y, X = NULL, A, lkj_prior = 2, beta_prior = c(1, 1),
           iter = 3000, warmup = floor(iter/2), chains = 4, cores = chains,
           model_file = NULL, control = NULL, cmd_stan = TRUE, blend_A = FALSE,
           residual_structure = c("unstructured", "diagonal", "shared_factor"),
           genetic_structure = c("unstructured", "factor"), n_factors = NULL,
           hs_global_scale = 1, hs_slab_scale = 1, column_decay = 0.8,
           eigen_A = NULL, correlation_prior = c("lkj", "size"),
           prior_basis = "phenotypic", ...)

lm_phen_cov(Y, X = NULL, lkj_prior = 2, iter = 3000, warmup = floor(iter/2),
            chains = 4, cores = chains, control = list(adapt_delta = 0.9),
            cmd_stan = TRUE, model_file = NULL,
            covariance_structure = c("unstructured", "factor"), n_factors = NULL,
            hs_global_scale = 1, hs_slab_scale = 1, column_decay = 0.8, ...)

lmm_animal_gibbs(Y, X = NULL, A, iter = 1000, warmup = floor(iter/2), thin = 1,
                 V = NULL, nu = NULL)

lmm_animal_reml(Y, X = NULL, A, eigen_A = NULL, max_iter = 200)
```

`Y` is a numeric matrix (individuals × traits) or a vector; `X` defaults
to an intercept; `A` is a symmetric **positive-semidefinite**
relationship matrix matched to `Y` by row names when both are named.
`...` is forwarded to the sampler (`seed`, `refresh`, `init`,
`show_messages`).

`control = NULL` sets `adapt_delta = 0.9` for
`genetic_structure = "factor"` with unstructured or diagonal `E`, and
`0.99` for everything else (univariate, unstructured `G`, shared
factor). A `control` list you pass replaces that default entirely, so
include `adapt_delta` if you set any other option.

### Relationship matrix and `eigen_A`

- The animal models take `A` through its eigendecomposition (`Q`,
  `lambda` in ascending order), computed once per fit in R (`O(N^3)`
  time, `O(N^2)` memory).
- **Singular positive-semidefinite `A` is accepted directly**
  (duplicated individuals, centered VanRaden GRMs): a zero eigenvalue
  leaves that rotated record’s covariance equal to `E`. `blend_A = TRUE`
  optionally replaces `A` with `0.99 * A + 0.01 * I` (useful for custom
  `model_file`s declaring `cov_matrix[N] A`).
- When fitting many models on the same `A`, compute
  `e <- eigen(A, symmetric = TRUE)` once and pass
  `eigen_A = list(Q = e$vectors, lambda = e$values)`. Reordering by name
  and `blend_A` are applied automatically, and `eigen_A` is validated
  (orthonormality and reconstruction on two probe vectors) before
  sampling. Any solver works (e.g., `torch::linalg_eigh()` on a GPU).
- A custom `model_file` also receives `A` alongside `Q` and `lambda`.

### Recorded fit attributes and reported quantities

Both model functions return a `CmdStanMCMC` (or `stanfit` when
`cmd_stan = FALSE`) carrying configuration attributes:

- [`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md):
  `genetic_structure`, `residual_structure`, `n_factors` (factor fits),
  `lkj_prior`, `beta_prior`, `correlation_prior`, `prior_basis`,
  `hs_global_scale`, `hs_slab_scale`, `column_decay`.
- [`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md):
  `covariance_structure`, `n_factors` (factor fits), `lkj_prior`,
  `hs_global_scale`, `hs_slab_scale`, `column_decay`.
- Both: `x_names`, `y_names`, `custom_model`, `stanimal_data`.

| Fit | Reported quantities |
|----|----|
| univariate | `sigma_G`, `sigma_E`, `h2`, `beta`, `log_lik` |
| multivariate, unstructured | `G`, `E`, `P`, `corrG`, `sigma_G`, `sigma_E`, `h2`, `beta`, `log_lik` |
| `correlation_prior = "size"` | unstructured + `rho_G`, `rho_E`, `sigma_size_G`, `sigma_size_E`, `size_loadings_G`, `size_loadings_E`, `integration_G`, `integration_E` |
| factor `G` | \+ `loadings`, `uniqueness`, `communality`, `factor_magnitude`, `s_G` |
| shared factor | \+ `loadings`, `uniqueness`, `communality`, `factor_magnitude`, `factor_heritability`, `genetic_uniqueness`, `residual_uniqueness` |
| [`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md) | `P`, `corrP`, `sigma_P`, `beta`, `log_lik` (+ `loadings`, `uniqueness`, `communality`, `factor_magnitude` for `"factor"`) |

### Reading the draws

``` r

fit$summary(c("G", "h2"))          # tidy summary of raw Stan variables
fit_draws(fit)                     # list of arrays: traits first, draws last
draws_mean(fit, "G")               # posterior mean matrix
draws_quantile(fit, "corrG")       # 2.5% and 97.5% as a 3-d array
rename_beta(fit)                   # beta named after the columns of X
animal_parameter_draws(fit)        # standardized parameter draws list
```

For fits of
[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
scores, `to_draws_list(back_transform(fit, ss))` returns one posterior
draws matrix per back-transformed quantity. Factor extras keep their
natural shape: `loadings` is **trait × factor × draw**;
`factor_magnitude` and `factor_heritability` are **factor × draw**.

## Incomplete trait records

Pass `NA`s directly in `Y`. Every row with at least one observed trait
is kept (each trait needs at least two observed values for
standardization).

- **[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
  — analytic per pattern.** Missing traits are integrated out per
  missingness pattern, adding no parameters. Fully missing rows are an
  error.
- **[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
  — latent `Y_mis` parameters.** Because relatives inform a gap, missing
  values become parameters on the standardized scale with a flat prior,
  keeping the posterior over `G`, `E` and `beta` exact. Fully missing
  rows are allowed. Cost grows with the number of gaps; avoid
  `residual_structure = "diagonal"` with small samples and many gaps.
  Judge convergence on `G`, `E`, `P` and `h2`, not `Y_mis`.

Retrieve completed data via `imputed_data(fit)` (individuals × traits ×
draws, original scale) — never from raw `Y_mis` draws. These are
multiple imputations; do not collapse them into one matrix and treat it
as observed data. Rows with missing *predictors* are still dropped by
[`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md).

Pre-modeling helpers also accept `NA`s:
[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
performs **point** EM MVN completion and stores completion uncertainty
in `scores_sd` (`0` for complete rows), which does not propagate into
downstream fits. Use `n_shape` if completed shape data lack full rank.
[`pc1_variance_share()`](https://diogro.github.io/stanimal/reference/pc1_variance_share.md)
and
[`plot_G_ellipses()`](https://diogro.github.io/stanimal/reference/plot_G_ellipses.md)
handle gaps as well.

## Model comparison and predictive checks

``` r

fit_loo(fit)                                   # PSIS-LOO (also loo::loo(fit))
loo::loo_compare(fit_loo(a), fit_loo(b))       # ELPD difference
posterior_predictive(fit)                      # response replicates
```

- **Animal fits default to `unit = "individual"`** (non-factorized LOO,
  Bürkner, Gabry & Vehtari 2021): each animal’s term is the density of
  its observed traits given every other animal (own gaps integrated out,
  others’ gaps conditioned on sampled `Y_mis`). Fully missing animals
  have no term. `attr(result, "units")` names each term. Cost is one
  `eigen(A)` (skip with `eigen_A`) plus two `N × N` by `N × K` products
  per draw (~45 s at `N = 505`, `K = 12`, 8,000 draws).
- `unit = "record"` reads the model’s eigenbasis `log_lik` and is
  refused when gaps are present. Phenotypic fits already have one term
  per individual.
- Compare only fits to the same response, observations, missingness and
  `unit` (individual-level terms are refused for custom `model_file`s).
  Absolute ELPDs are on the standardized response scale, carrying a
  data-dependent constant that cancels in `loo_compare()`.
- **Raw traits vs
  [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
  scores:** pass `transform = ss` to `fit_loo(ss_fit, transform = ss)`
  to apply the exact Jacobian shift onto the trait scale (complete
  responses with all shape axes kept only; refused otherwise).
- Check `pareto_k`: values above `0.7` flag unreliable importance
  sampling.
- [`posterior_predictive()`](https://diogro.github.io/stanimal/reference/posterior_predictive.md)
  simulates replicates using `G`/`E` (or `P`) and reports observed
  means, SDs and correlations against replicates with tail probabilities
  (extremes warn; middling values do not prove fit).

## Breeding values

``` r

ebv <- breeding_values(fit)
ebv$values        # individuals x traits, response-scale deviations from X beta
ebv$se            # conditional SD at posterior means of G, E, beta
ebv$reliability   # 1 - Var(u | y_obs) / (A_nn G_kk), in [0, 1]
```

Empirical Bayes only: covariance-parameter uncertainty is not
propagated, so do not treat `ebv$values` as data in downstream
regressions. Requires the `stanimal_data` attribute
([`lmm_animal_gibbs()`](https://diogro.github.io/stanimal/reference/lmm_animal_gibbs.md)
and
[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
are refused). With gaps, point predictions plug in posterior-mean
imputations and SE/reliability factorize a dense `m × m` matrix
(`se = FALSE` skips it).

[`lmm_animal_reml()`](https://diogro.github.io/stanimal/reference/lmm_animal_reml.md)
fits are accepted too and give the usual BLUPs at the REML estimates.
Gaps are conditioned on exactly, with no imputation (`ndraws` and `seed`
are ignored). `se` is the square root of the prediction error variance,
including the uncertainty of `beta`, so it is slightly larger than for
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
fits, which take `beta` as known. `reliability` is `NA` for a trait with
zero estimated genetic variance.

## Choosing the model

- **Residual structure.** Default `"unstructured"` fits a full `E`.
  `"diagonal"` forces environmental covariance into `G` and inflates
  `h2`; use it only when errors are genuinely independent.
  `"shared_factor"` puts `G` and `E` on the same latent factors with a
  heritability per factor.
- **Prior basis (`prior_basis`).** Default `"phenotypic"` applies the
  scale and LKJ priors on the principal axes of the residual phenotypic
  covariance (`G = T G_b T'`, `E = T E_b T'`), pooling axis
  heritabilities toward `h2_common`
  (`logit(h2_basis) = logit(h2_common) + tau_h2 z`, `beta_prior` on
  `h2_common`, `tau_h2 ~ half-normal(0, 0.5)`). It shrinks `G` toward
  the shape of `P` rather than toward independence, avoiding the severe
  trait-basis LKJ shrinkage on integrated traits. Known costs:
  heritability inflation (~0.1) at `N = 150`, slight error increase at
  very low `h2`, and correlation shrinkage when `G` and `P` diverge in
  shape at low `h2` or small `N`. Defined only for unstructured `G` and
  `E` with `correlation_prior = "lkj"`, `K >= 2` and no `model_file`;
  other models use `"traits"`. Use `prior_basis = "traits"` for fits to
  [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
  scores so pooling does not shrink a size–shape heritability
  difference.
- **Testing proportionality & `correlation_prior = "size"`.** To check
  the default at `N >= 300`, fit
  [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
  scores with `prior_basis = "traits"` and check whether the 95% CI of
  the size–shape heritability difference excludes zero. At small samples
  (`N ~ 150`) where that interval is wide, compare the default against
  `correlation_prior = "size"`, which models each correlation matrix as
  one dense size factor plus an LKJ remainder (`D (l l' + R) D`,
  `l_k = mu + sigma z_k`, `rho = mu^2 / (1 + mu^2) ~ Beta(1, 1)`,
  `sigma ~ half-normal(0, 1)`). Disagreement warns of weak data or prior
  conflict — do not default to the size prior for small samples (at
  `h2 = 0.05`–`0.1` it overshoots severely), and do not use
  `prior_basis = "traits"` as the diagnostic (it diverges most where the
  default is right). Sampling is ~3× slower than LKJ.
- **[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)**
  estimates the **residual** phenotypic covariance `P` after `X` (not
  the marginal covariance of `Y`).
- **[`lmm_animal_laplace()`](https://diogro.github.io/stanimal/reference/laplace.md)
  /
  [`lm_phen_cov_laplace()`](https://diogro.github.io/stanimal/reference/laplace.md)**
  fit Gaussian mode approximations (`cmdstanr` only, no `Rhat`/ESS,
  refused by draw-based tools; see
  [`vignette("laplace", package = "stanimal")`](https://diogro.github.io/stanimal/articles/laplace.md)).
- **[`lmm_animal_reml()`](https://diogro.github.io/stanimal/reference/lmm_animal_reml.md)**
  maximizes the restricted likelihood of the model with unstructured `G`
  and `E` (indri’s solver, no Stan). It returns a list of matrices on
  the scale of `Y` (`G`, `E`, `P`, `corrG`, `h2`, `beta`, `G_se`,
  `G_vcov`, `loglik`, `converged`), not draws, so draw-based tools
  refuse it;
  [`breeding_values()`](https://diogro.github.io/stanimal/reference/breeding_values.md)
  accepts it. Gaps in `Y` are handled exactly, at some cost in time (1.4
  s with 1000 gaps in 500 individuals by 5 traits, against 0.01 s
  without). Estimates of `G` on the boundary (correlations of ±1, zero
  variances) occur with weak data, and `G_se` is not reliable there. See
  [`vignette("reml", package = "stanimal")`](https://diogro.github.io/stanimal/articles/reml.md).
- **[`lmm_animal_gibbs()`](https://diogro.github.io/stanimal/reference/lmm_animal_gibbs.md)**
  is a single-chain inverse-Wishart Gibbs sampler for teaching and
  comparison only (scale `nu * V` on raw `Y` scale, defaults
  `diag(K) / 2` and `K + 1`).

## Prior choices, hardest first

1.  **`n_factors`.** `NULL` falls back to
    `min(K - 1, max(2, floor(sqrt(K))), 20)` with a warning.
    `suggest_n_factors(Y, X)` (parallel analysis on residual
    correlations) is an **upper bound**, not a target; use
    [`scree_eigenvalues()`](https://diogro.github.io/stanimal/reference/scree_eigenvalues.md)
    and stop where eigenvalues flatten.
2.  **`column_decay`** (default `0.8`). Scales column `m` by
    `column_decay^(m - 1)` to discourage label switching (`1` =
    exchangeable). Two comparable factors often need `0.5`; with many
    factors `0.5` over-shrinks later columns (`0.5^4 = 1/16`).
3.  **`hs_global_scale`, `hs_slab_scale`** (both default `1`).
    Regularized horseshoe on loadings (Piironen & Vehtari 2017). The
    slab bounds loading prior SDs, not realized values; in ordinary
    factor models communality is `q / (1 + q)` and depends jointly on
    both scales, local scales, `n_factors` and `column_decay`. Report
    all settings when data are weak.
4.  **`lkj_prior` and `beta_prior`.** `lkj_prior` (default `2`) applies
    to unstructured `G` (even with diagonal `E`) and unstructured `E`
    (even with factor `G`). Even `LKJ(1)` concentrates marginal
    correlations toward zero as `K` grows (`[-0.53, 0.53]` at `K = 12`).
    `beta_prior` (default `c(1, 1)`) acts on `h2` (univariate,
    `prior_basis = "traits"`, ordinary factor), on `h2_common` (default
    unstructured), or on `factor_heritability` (`shared_factor`).
    Writing `s_G = sqrt(h2) s_P` and `s_E = sqrt(1 - h2) s_P` avoids the
    U-shaped `1 / sqrt(h2 (1 - h2))` prior induced by equal half-normals
    on standardized scales (~14% mass below `0.05` and above `0.95`).
    Unused prior arguments are still validated and warn rather than
    error.

### What is actually identified

| Quantity | Depends on orientation? |
|----|----|
| `G`, `E`, `P`, `corrG`, `corrP`, `sigma_G`, `sigma_E`, `h2` | no |
| `communality`, `uniqueness`, `s_G` (non-shared models) | no |
| `loadings`, `factor_magnitude` | **yes** (likelihood depends only on `ΛΛ'`) |
| `factor_heritability` (`shared_factor`) | **partly** (invariant to sign flips and permutations, not general rotations) |

[`fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.md)
(and
[`draws_mean()`](https://diogro.github.io/stanimal/reference/draws_mean.md)
/
[`draws_quantile()`](https://diogro.github.io/stanimal/reference/draws_mean.md))
aligns column signs automatically, whereas raw `fit$draws("loadings")`
does not. Column permutations and rotations are not aligned. Triage
order for a factor fit: check `G`/`P` and `communality` `Rhat` → if
clean, ignore `loadings` `Rhat` → otherwise reduce `n_factors` → then
lower `column_decay`.

### Checking a prior

`plot_prior_posterior(fit)` and `plot_forest(fit)` reconstruct the prior
from recorded metadata for unstructured (including
`correlation_prior = "size"` and rotated `prior_basis`) and ordinary
factor animal fits. `shared_factor`, custom `model_file` fits, and bare
draws need explicit `prior` draws from
[`animal_prior_draws()`](https://diogro.github.io/stanimal/reference/animal_prior_draws.md)
(matching `trait_names` and parameter types).

## Anti-patterns

- **Do not fit a factor model on
  [`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)
  scores** — the rotation makes every loading dense, defeating sparsity
  shrinkage.
- **Do not read `factor_magnitude` as “importance”** unless
  `column_decay` pins the column order.
- **Do not compare covariances with absolute RMSE** — entries can be
  ~`1e-3`; use correlations and relative MSE.
- **Do not assume `P` is the marginal covariance** — it is the residual
  covariance after `X`.
- **Do not assume chains share a start** — each draws `U(-1, 1)` on the
  unconstrained scale (`init = 1`). Pass `init` explicitly if needed.

## Where to look next

- `README.md` — narrative guide, worked examples and model equations.
- Vignettes: `browseVignettes("stanimal")` or
  <https://diogro.github.io/stanimal/> (sources:
  `vignettes/*.Rmd.orig`).
- `examples/` — simulation studies and manuscript scripts
  (`examples/manuscript/`).
- [`?lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md),
  [`?lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md),
  [`?size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md),
  [`?makeA`](https://diogro.github.io/stanimal/reference/makeA.md) —
  argument details.
- `DEVELOPMENT.md` — repository layout, build/test commands and traps.

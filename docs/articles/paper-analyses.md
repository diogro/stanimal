# Analyses in the paper

This article walks through the analyses of the paper that describes
stanimal: two simulation studies, a worked example on real data and a
comparison with other packages. The code below is the core of each
analysis. It is shown and not run here, because the full studies fit
several hundred models and take hours on many cores. The complete
scripts, with caching, parallel execution and the code for every figure
and table, are in
[`examples/manuscript/`](https://github.com/diogro/stanimal/tree/master/examples/manuscript)
in the repository.

The figures and numbers are those of the paper, from stanimal 0.9.1 and
CmdStan 2.40.0.

``` r

library(stanimal)
```

## Recovery of a known covariance structure

Twelve traits are simulated on a five-generation pedigree of 600
individuals, with an intercept, a sex effect and an age effect. In
Scenario A the genetic covariance is a fixed three-factor matrix with
overlapping factors. In Scenario B it has no factor structure and is
drawn anew in each replicate.

``` r

n_traits <- 12L
traits <- sprintf("t%02d", seq_len(n_traits))

# Scenario A: three overlapping factors plus trait-specific variance
Lambda_A <- matrix(0, n_traits, 3)
Lambda_A[1:6, 1]  <- c(0.75, 0.70, 0.65, 0.60, 0.50, 0.40)
Lambda_A[4:9, 2]  <- c(0.45, -0.55, 0.65, 0.70, 0.60, -0.50)
Lambda_A[c(7:12, 1:2), 3] <- c(0.30, 0.35, 0.45, 0.50, 0.45, 0.40, -0.30, 0.25)
psi_A <- c(0.30, 0.25, 0.40, 0.20, 0.35, 0.45, 0.30, 0.25, 0.50, 0.40, 0.55,
           0.60)
G_A <- Lambda_A %*% t(Lambda_A) + diag(psi_A)

# Scenario B: a partial-correlation G, redrawn until well enough conditioned
draw_G_B <- function(bound = 1e4) {
  repeat {
    G <- random_covariance(n_traits, min_var = 0.25, max_var = 0.6,
                           method = "partial", trait_names = traits)
    ev <- eigen(cov2cor(G), symmetric = TRUE, only.values = TRUE)$values
    if (max(ev) / min(ev) < bound) return(G)
  }
}
```

Each replicate draws its own pedigree, fixed effects, residual
covariance and data.

``` r

simulate_replicate <- function(scenario, rep) {
  set.seed(switch(scenario, A = 20261200L, B = 20261300L) + rep)
  n_gen <- 5L; n_breed <- 120L
  ped <- data.frame(id = seq_len(n_gen * n_breed), sire = NA_integer_,
                    dam = NA_integer_, sex = NA_character_)
  ped$sex[seq_len(n_breed)] <- sample(rep(c("M", "F"), each = n_breed / 2))
  for (g in 2:n_gen) {
    kids <- ((g - 1) * n_breed + 1):(g * n_breed)
    pool <- ped[ped$id < min(kids), ]
    ped$sire[kids] <- sample(pool$id[pool$sex == "M"], n_breed, TRUE)
    ped$dam[kids]  <- sample(pool$id[pool$sex == "F"], n_breed, TRUE)
    ped$sex[kids]  <- sample(c("M", "F"), n_breed, TRUE)
  }
  A <- makeA(ped)
  G <- if (scenario == "A") G_A else draw_G_B()
  E <- random_covariance(n_traits, min_var = 0.6, max_var = 1.0,
                         method = "lkj", lkj_prior = 2, trait_names = traits)
  n <- nrow(A)
  X <- cbind(Intercept = 1, sex = rbinom(n, 1, 0.5),
             age = round(rnorm(n, 3, 0.5), 2))
  B <- rbind(rep(10, n_traits), seq(-1, 1.5, length.out = n_traits),
             seq(-0.4, 0.7, length.out = n_traits))
  Y <- X %*% B +
    t(chol(A)) %*% matrix(rnorm(n * n_traits), n) %*% chol(G) +
    matrix(rnorm(n * n_traits), n) %*% chol(E)
  colnames(Y) <- traits
  list(Y = Y, X = X, A = A, G = G, E = E)
}
```

Every replicate is fitted with an unstructured `G` and with factor
models of different rank, all with an unstructured `E`. The relationship
matrix is decomposed once and reused for the fit and for the
leave-one-individual-out comparison.

``` r

sim <- simulate_replicate("A", 1)
eig <- eigen(sim$A, symmetric = TRUE)
eigen_A <- list(Q = eig$vectors, lambda = eig$values)

structures <- list(
  "unstructured" = list(genetic_structure = "unstructured"),
  "factor M = 2" = list(genetic_structure = "factor", n_factors = 2L),
  "factor M = 3" = list(genetic_structure = "factor", n_factors = 3L),
  "factor M = 5" = list(genetic_structure = "factor", n_factors = 5L))

fits <- lapply(structures, function(spec)
  do.call(lmm_animal, c(list(sim$Y, sim$X, sim$A, iter = 2000, warmup = 1000,
                             chains = 4, residual_structure = "unstructured",
                             eigen_A = eigen_A), spec)))

# recovery: relative mean squared error of the posterior mean
relative_mse <- function(estimate, truth)
  mean((estimate - truth)^2) / mean(truth^2)
sapply(fits, function(fit) relative_mse(draws_mean(fit, "G"), sim$G))

# held-out prediction, one individual at a time
loo::loo_compare(lapply(fits, fit_loo, eigen_A = eigen_A))
```

Over 20 replicates of each scenario, the generating number of factors
gives the lowest error in Scenario A, too many factors cost little and
too few cost more. In Scenario B a factor model with five factors
recovers the unstructured `G` better than the unstructured model does.

![Relative root mean squared error of each structure in the 20
replicates of Scenario A (top) and Scenario B (bottom). Each point is
one replicate, the bar is the median, and the generating structure is in
blue.](paper-figures/recovery_replicates.png)

Relative root mean squared error of each structure in the 20 replicates
of Scenario A (top) and Scenario B (bottom). Each point is one
replicate, the bar is the median, and the generating structure is in
blue.

| Scenario | `G` | rel. MSE `G` | rel. MSE `h2` | rel. MSE corr | ranked first | \> 2 SE behind |
|----|----|---:|---:|---:|---:|---:|
| A | factor, M = 2 | 0.118 | 0.021 | 0.226 | 0.00 | 0.90 |
|  | factor, M = 3 (generating) | 0.071 | 0.015 | 0.097 | 0.85 |  |
|  | factor, M = 5 | 0.072 | 0.015 | 0.103 | 0.10 | 0.30 |
|  | unstructured | 0.090 | 0.017 | 0.127 | 0.05 | 0.70 |
| B | factor, M = 3 | 0.098 | 0.037 | 0.105 | 0.05 | 0.70 |
|  | factor, M = 5 | 0.086 | 0.028 | 0.091 | 0.60 | 0.20 |
|  | unstructured (generating) | 0.112 | 0.029 | 0.142 | 0.35 |  |

Scripts: `recovery_simulation.R`, `recovery_replicates.R`, and
`recovery.R` for the fits that misstate the residual structure.

## Size and shape on integrated traits

Morphological traits often share one size axis, so their correlations
are all large and positive. Here `G` and `E` are drawn with a prescribed
integration, the relative variance of the eigenvalues of the correlation
matrix, on the same pedigree design.

``` r

level <- 0.6   # 0.2 or 0.6
G <- random_covariance(n_traits, min_var = 0.25, max_var = 0.6,
                       method = "factor", integration = level,
                       trait_names = traits)
E <- random_covariance(n_traits, min_var = 0.6, max_var = 1.0,
                       method = "factor", integration = level,
                       trait_names = traits)
```

Each data set is fitted seven ways. Five fits use the raw traits, and
two use size and shape scores.

``` r

# raw traits, default priors
fit_raw <- lmm_animal(Y, X, A, eigen_A = eigen_A)
# raw traits, prior on the heritabilities
fit_h2 <- lmm_animal(Y, X, A, parametrization = "h2", eigen_A = eigen_A)
# raw traits, a prior on the correlations that expects a size axis
fit_size <- lmm_animal(Y, X, A, correlation_prior = "size", eigen_A = eigen_A)
fit_shared <- lmm_animal(Y, X, A, correlation_prior = "shared_size",
                         eigen_A = eigen_A)
# raw traits, three factors
fit_factor <- lmm_animal(Y, X, A, genetic_structure = "factor", n_factors = 3,
                         eigen_A = eigen_A)

# size and shape scores, back-transformed to the traits
ss <- size_shape(Y)
fit_ss <- lmm_animal(ss$scores, X, A, eigen_A = eigen_A)
fit_ss4 <- lmm_animal(ss$scores, X, A, lkj_prior = 4, eigen_A = eigen_A)
G_ss <- to_draws_list(back_transform(fit_ss, ss))$G
```

The unstructured model on the raw traits under the default prior shrinks
the heritabilities and the genetic correlations toward zero. The size
prior and the size and shape basis both recover them, and the size and
shape basis samples fastest.

![Twelve integrated traits fitted on the raw scale and in size and shape
coordinates. (A) Relative MSE with 600 individuals at integration 0.2
and 0.6. (B) Estimated over true heritability and mean absolute genetic
correlation as the sample grows. (C) Effective sample size per gradient
evaluation relative to the raw fit.](paper-figures/size_shape.png)

Twelve integrated traits fitted on the raw scale and in size and shape
coordinates. (A) Relative MSE with 600 individuals at integration 0.2
and 0.6. (B) Estimated over true heritability and mean absolute genetic
correlation as the sample grows. (C) Effective sample size per gradient
evaluation relative to the raw fit.

Scripts: `size_shape_mixing.R` (run again with `--n_breed 240` and
`--n_breed 480` for 1,200 and 2,400 individuals) and
`size_shape_figures.R`.

## Cranial traits of opossums

The package ships 35 cranial distances of 553 gray short-tailed opossums
and their genomic relationship matrix. Twelve of the distances are
chosen to avoid a dominant size axis, by a random search that favours a
wide spread of correlations and penalises a first principal component
above 30%.

``` r

traits35 <- setdiff(names(opossum), c("id", "sex", "age"))
ok35 <- complete.cases(opossum[traits35]) & !is.na(opossum$sex) &
  !is.na(opossum$age)
resid35 <- sapply(traits35, function(trait)
  residuals(lm(reformulate(c("sex", "age"), trait), data = opossum[ok35, ])))
R35 <- cor(resid35)

set.seed(20261105)
best_score <- -Inf
for (i in 1:50000) {
  set <- sample(traits35, 12L)
  ev <- eigen(R35[set, set], symmetric = TRUE, only.values = TRUE)$values
  score <- sd(abs(R35[set, set][lower.tri(diag(12))])) -
    2 * max(0, ev[1] / sum(ev) - 0.30)
  if (score > best_score) { best_score <- score; traits <- sort(set) }
}
```

The traits are log-transformed and fitted with sex and age as fixed
effects.

``` r

dat <- opossum
dat[traits] <- log(dat[traits])
dat <- dat[complete.cases(dat[traits]) & !is.na(dat$sex) & !is.na(dat$age), ]
Y <- as.matrix(dat[traits]); rownames(Y) <- dat$id
X <- model.matrix(~ sex + age, data = dat)
A <- opossum_grm[dat$id, dat$id]
eig <- eigen(A, symmetric = TRUE)
eigen_A <- list(Q = eig$vectors, lambda = eig$values)

fit <- function(...)
  lmm_animal(Y, X, A, iter = 4000, warmup = 2000, chains = 4,
             seed = 20261106L, eigen_A = eigen_A, ...)

fits <- list(
  "unstructured"      = fit(),
  "LKJ(1)"            = fit(lkj_prior = 1),
  "prior on h2"       = fit(parametrization = "h2"),
  "size prior"        = fit(correlation_prior = "size"),
  "shared size prior" = fit(correlation_prior = "shared_size"),
  "two factors"       = fit(genetic_structure = "factor", n_factors = 2),
  "three factors"     = fit(genetic_structure = "factor", n_factors = 3))

# the unstructured model on size and shape scores
ss <- size_shape(Y)
fit_ss <- lmm_animal(ss$scores, X, A, iter = 4000, warmup = 2000, chains = 4,
                     seed = 20261106L, eigen_A = eigen_A)
```

All the fits are compared by leave-one-individual-out prediction. The
size and shape fit is moved to the scale of the traits with `transform`,
so it is compared with the others directly.

``` r

loos <- lapply(fits, fit_loo, eigen_A = eigen_A)
loos[["size and shape"]] <- fit_loo(fit_ss, eigen_A = eigen_A, transform = ss)
loo::loo_compare(loos)
```

Under the default prior the genetic correlations sit at their prior, and
3 of the 66 are resolved. The priors and the basis that expect a size
axis resolve 19 to 28. Prediction places the default fits behind the
best by a little more than two standard errors, and does not rank the
alternatives.

![Posterior mean genetic correlations of the 12 traits under the
unstructured model (A), two factors (B), three factors (C), size and
shape scores (D), the size prior (E) and the shared size prior
(F).](paper-figures/opossum_corrG.png)

Posterior mean genetic correlations of the 12 traits under the
unstructured model (A), two factors (B), three factors (C), size and
shape scores (D), the size prior (E) and the shared size prior (F).

| `G` | mean `h2` | mean abs. genetic correlation | resolved pairs | ELPD behind best (SE) |
|----|---:|---:|---:|---:|
| unstructured | 0.120 | 0.219 | 3 | 11.1 (4.6) |
| unstructured, LKJ(1) | 0.122 | 0.234 | 3 | 11.9 (4.4) |
| unstructured, prior on `h2` | 0.132 | 0.221 | 3 | 8.7 (4.2) |
| unstructured, size prior | 0.168 | 0.417 | 19 | 6.3 (1.7) |
| unstructured, shared size prior | 0.177 | 0.368 | 28 | best |
| two factors | 0.142 | 0.277 | 9 | 4.8 (4.1) |
| three factors | 0.140 | 0.280 | 8 | 5.2 (3.8) |
| size and shape | 0.163 | 0.321 | 19 | 5.5 (4.7) |
| size and shape, LKJ(4) | 0.162 | 0.310 | 20 | 3.5 (4.8) |

![Heritabilities of the 12 traits under six of the models, with 95%
intervals.](paper-figures/opossum_h2.png)

Heritabilities of the 12 traits under six of the models, with 95%
intervals.

Scripts: `opossum.R`, `opossum_size_shape.R`, `opossum_numbers.R` and
`opossum_figures.R`.

## Comparison with other packages

The same unstructured animal model is fitted to 20 simulated data sets
of six traits and 500 individuals with stanimal, brms, MCMCglmm, BGLR,
sommer and ASReml-R. The stanimal fit is the default call.

``` r

design <- animal_design(cbind(t1, t2, t3, t4, t5, t6) ~ sex + age, dat,
                        pedigree = ped)
fit <- lmm_animal(design$Y, design$X, design$A, iter = 2000, warmup = 1000,
                  chains = 4)
```

All six packages find essentially the same `G`. The two restricted
maximum likelihood packages are the fastest, and among the four samplers
stanimal delivers the most effective draws per second, 7 times as many
as BGLR, 39 times as many as MCMCglmm and 290 times as many as brms.

Script: `package_comparison.R`, which also has the calls and the priors
used for the other five packages.

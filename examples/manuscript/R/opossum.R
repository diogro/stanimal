# Opossum: unstructured against two and three factors, twelve traits
#
# Five fits on the same data: unstructured G (LKJ(2), the default), unstructured
# G with LKJ(1), unstructured G with the h2 parametrisation (a beta prior on the
# heritabilities instead of half-normals on the two scales), and factor G with
# two and three factors. Every fit records its leave-one-individual-out LOO
# (fit_loo(), stanimal > 0.8.1) and its convergence diagnostics, including the
# largest Rhat and the parameter it belongs to.
#
# The worked example for the manuscript. Twelve of the 35 cranial distances on
# the opossums, with a genomic relationship matrix from 3,696 markers, chosen by
# a random search (below) for a set whose 66 pairwise phenotypic correlations
# are widely spread and whose first principal component is not dominant (PC1
# 0.30, mean |r| 0.20). That is the property the mouse selections lacked, where PC1
# ran at 0.89 to 0.93 and the heritability followed the prior.
#
# Traits on the log scale, the usual morphometric transformation, although the
# published analysis of these data used them untransformed. Default priors
# throughout, so the slab is 1 and states a prior communality of 0.5.
#
# 4,000 iterations with 2,000 warm-up, because the factor orientation is harder
# to pin as the trait count grows. The default LKJ(2) prior on the correlation
# matrices shrinks correlations toward zero, which at twelve traits could be
# pushing the genetic correlations down; a milder-shrinkage unstructured fit
# (lkj_prior = 1) is run alongside to check.
#
# Fits are cached as extracted posterior draws, the LOO object and the sampler
# diagnostics, not as the fit handle, because a handle dies with the temporary
# CSV files CmdStan writes. log_lik is not cached: fit_loo() computes the
# individual-level terms from G, E and beta inside this script.
#
# Run from the manuscript root:
#   Rscript R/opossum.R
# Writes R/results/opossum12_fits.csv, R/results/opossum12_traits.txt and
# R/results/opossum12_meta.csv, and caches the five fits as
# $STANIMAL_MS_CACHE/opossum12_<label>.rds. R/opossum_numbers.R and
# R/opossum_figures.R read those caches.

cache_dir <- Sys.getenv("STANIMAL_MS_CACHE", path.expand("~/.cache/stanimal-manuscript"))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
library(stanimal)

# Both objects come from the lazy-load database when the package is attached;

## Trait selection -------------------------------------------------------------
# A random search over 50,000 subsets of 12 of the 35 distances, on the
# correlations of the residuals after sex and age in the animals complete on all
# 35. A subset scores the standard deviation of its 66 absolute correlations,
# penalised when the first principal component takes more than 30% of the
# variance. The same search at 16 traits is R/opossum_timing16.R. Log-transforming the
# traits first gives the same subset.
traits35 <- setdiff(names(opossum), c("id", "sex", "age"))
ok35 <- stats::complete.cases(opossum[traits35]) & !is.na(opossum$sex) &
  !is.na(opossum$age)
resid35 <- sapply(traits35, function(trait)
  stats::residuals(stats::lm(stats::reformulate(c("sex", "age"), trait),
                             data = opossum[ok35, ])))
R35 <- stats::cor(resid35)
dimnames(R35) <- list(traits35, traits35)
set.seed(20261105)
best_score <- -Inf
for (i in 1:50000) {
  set <- sample(traits35, 12L)
  ev <- eigen(R35[set, set], symmetric = TRUE, only.values = TRUE)$values
  score <- stats::sd(abs(R35[set, set][lower.tri(diag(12))])) -
    2 * max(0, ev[1] / sum(ev) - 0.30)
  if (score > best_score) { best_score <- score; traits <- sort(set) }
}
stopifnot(identical(traits, c("BA_OPI", "BR_PT", "EAM_ZYGO", "NA_BR", "NSL_ZS",
                              "OPI_LD", "PM_ZS", "PT_BA", "PT_EAM", "PT_TSP",
                              "ZI_MT", "ZS_ZI")))

dat <- opossum
dat[traits] <- log(dat[traits])
ok <- stats::complete.cases(dat[traits]) & !is.na(dat$sex) & !is.na(dat$age)
dat <- dat[ok, ]

Y <- as.matrix(dat[traits])
rownames(Y) <- dat$id
X <- stats::model.matrix(~ sex + age, data = dat)
if (abs(mean(diag(opossum_grm)) - 1.05) > 0.05)
  stop("opossum_grm is not on the relationship scale (mean diagonal ",
       round(mean(diag(opossum_grm)), 3), "); install a stanimal with the ",
       "VanRaden matrix.", call. = FALSE)
A <- opossum_grm[dat$id, dat$id]
writeLines(traits, "R/results/opossum12_traits.txt")

# One decomposition of A for every fit and every LOO.
eig <- eigen(A, symmetric = TRUE)
eigen_A <- list(Q = eig$vectors, lambda = eig$values)

cat("Y:", nrow(Y), "x", ncol(Y), " A:", nrow(A), "x", ncol(A), "\n")

ess_min <- function(fit) {
  min(posterior::summarize_draws(fit$draws(variables = "G"),
                                 ess_bulk = posterior::ess_bulk)$ess_bulk,
      na.rm = TRUE)
}

# The largest Rhat over the identified quantities and the variable it belongs
# to. Loadings and factor magnitudes are excluded (their orientation is not
# identified, see AGENTS.md), and so is the unit diagonal of corrG.
worst_rhat <- function(fit) {
  vars <- intersect(c("G", "E", "h2", "corrG", "communality"),
                    fit$metadata()$stan_variables)
  s <- posterior::summarize_draws(fit$draws(variables = vars), "rhat")
  s <- s[is.finite(s$rhat), ]
  i <- which.max(s$rhat)
  list(value = s$rhat[i], variable = s$variable[i])
}

fit_one <- function(label, lkj_prior = 2, ...) {
  elapsed <- system.time(
    fit <- lmm_animal(Y, X, A, iter = 4000, warmup = 2000, chains = 4, cores = 4,
                      refresh = 0, seed = 20261106L, lkj_prior = lkj_prior,
                      eigen_A = eigen_A, ...)
  )[["elapsed"]]
  diag_s <- fit$diagnostic_summary(quiet = TRUE)
  h2 <- draws_mean(fit, "h2", traits = traits)
  corrG <- draws_mean(fit, "corrG", traits = traits)
  comm <- tryCatch(draws_mean(fit, "communality", traits = traits),
                   error = function(e) NULL)
  L <- tryCatch(draws_mean(fit, "loadings", traits = traits),
                error = function(e) NULL)
  loo <- suppressWarnings(fit_loo(fit, eigen_A = eigen_A))
  rhat <- worst_rhat(fit)

  cat(sprintf("\n== %s ==\nh2 %.3f [%.3f, %.3f]  mean|corrG| %.3f  %s\n",
              label, mean(h2), min(h2), max(h2),
              mean(abs(corrG[lower.tri(corrG)])),
              if (is.null(comm)) "" else sprintf("communality %.3f", mean(comm))))
  if (!is.null(loo))
    cat(sprintf("elpd %.1f  pareto k > 0.7: %d\n",
                loo$estimates["elpd_loo", "Estimate"],
                sum(loo$diagnostics$pareto_k > 0.7)))
  cat(sprintf("ESS %.0f  Rhat %.4f (%s)  E-BFMI min %.2f  treedepth %d  divergences %d  %.0f s\n",
              ess_min(fit), rhat$value, rhat$variable, min(diag_s$ebfmi),
              sum(diag_s$num_max_treedepth), sum(diag_s$num_divergent),
              elapsed))
  if (!is.null(L)) { cat("loadings:\n"); print(round(as.matrix(L), 2)) }

  # Cache the extracted draws, the LOO object and the diagnostics, which are
  # self-contained; the fit handle dies with its temporary CSV files.
  avail <- fit$metadata()$stan_variables
  vars <- intersect(c("G", "E", "h2", "corrG", "beta", "communality",
                      "uniqueness", "loadings", "factor_magnitude"), avail)
  saveRDS(list(draws = posterior::as_draws_array(fit$draws(variables = vars)),
               loo = loo,
               diagnostics = list(num_divergent = diag_s$num_divergent,
                                  num_max_treedepth = diag_s$num_max_treedepth,
                                  ebfmi = diag_s$ebfmi),
               time_s = elapsed),
          sprintf(file.path(cache_dir, "opossum12_%s.rds"), label))

  data.frame(fit = label, h2_mean = mean(h2), h2_min = min(h2),
             h2_max = max(h2),
             communality = if (is.null(comm)) NA_real_ else mean(comm),
             corrG_mean_abs = mean(abs(corrG[lower.tri(corrG)])),
             elpd = if (is.null(loo)) NA_real_ else
               loo$estimates["elpd_loo", "Estimate"],
             pareto_k_high = sum(loo$diagnostics$pareto_k > 0.7),
             pareto_k_max = max(loo$diagnostics$pareto_k),
             min_ess = ess_min(fit),
             max_rhat = rhat$value, max_rhat_variable = rhat$variable,
             ebfmi_min = min(diag_s$ebfmi),
             treedepth = sum(diag_s$num_max_treedepth),
             divergences = sum(diag_s$num_divergent),
             time_s = elapsed)
}

rows <- list()
run <- function(label, ...) {
  rows[[length(rows) + 1L]] <<- fit_one(label, ...)
  write.csv(do.call(rbind, rows), "R/results/opossum12_fits.csv", row.names = FALSE)
}

write.csv(data.frame(stanimal = as.character(packageVersion("stanimal")),
                     cmdstan = cmdstanr::cmdstan_version(),
                     R = as.character(getRversion()),
                     host = Sys.info()[["nodename"]],
                     n_individuals = nrow(Y), n_traits = ncol(Y),
                     seed = 20261106L),
          "R/results/opossum12_meta.csv", row.names = FALSE)
run("unstructured")
run("unstructured-lkj1", lkj_prior = 1)
run("unstructured-h2", parametrization = "h2")
run("factor-M2", genetic_structure = "factor", n_factors = 2)
run("factor-M3", genetic_structure = "factor", n_factors = 3)

cat("\n"); print(do.call(rbind, rows), row.names = FALSE, digits = 3)

# Every number the opossum section of the Results quotes
#
# Reads the five fits cached by R/opossum.R and the two size-shape and two
# size-prior fits of the same traits exported by R/opossum_size_shape.R, and
# writes, in long format, each
# quantity the text, the table and the captions use, so none is copied by hand:
#
#   R/results/opossum12_numbers.csv   fit, quantity, value
#   R/results/opossum12_resolved.csv  genetic correlations whose 95% interval
#                                     excludes zero, per fit
#   R/results/opossum12_loadings.csv  sign-aligned posterior mean loadings
#   R/results/opossum12_h2param.csv   per-trait h2 under the two
#                                     parametrisations of the unstructured model
#   R/results/opossum12_loo.csv       loo_compare() over the nine fits
#
# The size-shape fits are on the trait scale (back-transformed draws, and LOO
# terms moved to the trait scale with fit_loo(transform = )), so every
# quantity compares directly across all nine.
#
# Run from the manuscript root, after R/opossum.R and R/opossum_size_shape.R:
#   Rscript R/opossum_numbers.R

cache_dir <- Sys.getenv("STANIMAL_MS_CACHE",
                        path.expand("~/.cache/stanimal-manuscript"))
suppressMessages(library(stanimal))

traits <- readLines("R/results/opossum12_traits.txt")
K <- length(traits)
labels <- c("unstructured", "unstructured-lkj1", "unstructured-h2",
            "factor-M2", "factor-M3", "size-shape", "size-shape-lkj4",
            "size-prior", "shared-size-prior")
fits <- lapply(setNames(labels, labels), function(l)
  readRDS(file.path(cache_dir, sprintf("opossum12_%s.rds", l))))
fit_rows <- rbind(read.csv("R/results/opossum12_fits.csv"),
                  read.csv("R/results/opossum12_ss_fits.csv"))

rows <- list()
put <- function(fit, quantity, value)
  rows[[length(rows) + 1L]] <<- data.frame(fit = fit, quantity = quantity,
                                           value = value)
interval <- function(fit, quantity, x) {
  put(fit, quantity, mean(x))
  put(fit, paste0(quantity, "_low"), stats::quantile(x, 0.025, names = FALSE))
  put(fit, paste0(quantity, "_high"), stats::quantile(x, 0.975, names = FALSE))
}

## Data ------------------------------------------------------------------------
# The same subset as R/opossum.R: log-transformed traits, complete on the
# traits and both fixed effects.

dat <- opossum
dat[traits] <- log(dat[traits])
ok <- stats::complete.cases(dat[traits]) & !is.na(dat$sex) & !is.na(dat$age)
dat <- dat[ok, ]
Y <- as.matrix(dat[traits])
X <- stats::model.matrix(~ sex + age, data = dat)
A <- opossum_grm[dat$id, dat$id]
off <- A[lower.tri(A)]

put("data", "n_individuals", nrow(Y))
put("data", "n_traits", K)
put("data", "A_diag_min", min(diag(A)))
put("data", "A_diag_max", max(diag(A)))
put("data", "A_diag_mean", mean(diag(A)))
put("data", "A_offdiag_sd", stats::sd(off))
put("data", "A_min_eigenvalue",
    min(eigen(A, symmetric = TRUE, only.values = TRUE)$values))
R_raw <- stats::cor(Y)
R_res <- stats::cor(stats::lm.fit(X, Y)$residuals)
put("data", "phenotypic_mean_abs_r_raw", mean(abs(R_raw[lower.tri(R_raw)])))
put("data", "phenotypic_mean_abs_r_residual",
    mean(abs(R_res[lower.tri(R_res)])))
put("data", "residual_pc1_share",
    eigen(R_res, symmetric = TRUE, only.values = TRUE)$values[1] / K)

## Prior mean absolute correlation under LKJ(eta) ------------------------------
# A single correlation of an LKJ(eta) matrix of size K is 2B - 1 with
# B ~ Beta(a, a), a = eta - 1 + K / 2, so E|r| is a one-dimensional integral.

lkj_mean_abs <- function(eta, K) {
  a <- eta - 1 + K / 2
  stats::integrate(function(b) abs(2 * b - 1) * stats::dbeta(b, a, a),
                   0, 1)$value
}
put("prior", "lkj2_mean_abs_r", lkj_mean_abs(2, K))
put("prior", "lkj1_mean_abs_r", lkj_mean_abs(1, K))
# The size prior (correlation_prior = "size", LKJ(2) remainder) has no closed
# form, so its mean absolute correlation is simulated.
set.seed(20261114)
size_prior <- animal_prior_draws(K, 4000, lkj_prior = 2, correlation_prior = "size")
put("prior", "size_prior_mean_abs_r",
    mean(abs(size_prior$value[size_prior$type == "Genetic correlation"])))

## Per fit ---------------------------------------------------------------------

lower <- which(lower.tri(diag(K)))
pair_names <- sprintf("%s-%s", traits[col(diag(K))[lower]],
                      traits[row(diag(K))[lower]])
resolved_rows <- list()
loadings_rows <- list()

for (l in labels) {
  dm <- posterior::as_draws_matrix(fits[[l]]$draws)
  h2 <- dm[, sprintf("h2[%d]", seq_len(K)), drop = FALSE]
  h2_means <- colMeans(h2)
  interval(l, "h2_trait_average", rowMeans(h2))
  put(l, "h2_min", min(h2_means))
  put(l, "h2_max", max(h2_means))
  put(l, "h2_below_0.05", sum(h2_means < 0.05))

  rG <- sapply(lower, function(i)
    dm[, sprintf("corrG[%d,%d]", row(diag(K))[i], col(diag(K))[i])])
  interval(l, "mean_abs_rG", rowMeans(abs(rG)))
  lo <- apply(rG, 2, stats::quantile, 0.025)
  hi <- apply(rG, 2, stats::quantile, 0.975)
  ex <- lo > 0 | hi < 0
  put(l, "resolved_pairs", sum(ex))
  if (any(ex))
    resolved_rows[[l]] <- data.frame(fit = l, pair = pair_names[ex],
                                     mean = colMeans(rG)[ex],
                                     low = lo[ex], high = hi[ex])

  # residual phenotypic correlation, P = G + E, draw by draw
  G <- array(t(dm[, sprintf("G[%d,%d]", rep(1:K, K), rep(1:K, each = K))]),
             c(K, K, nrow(dm)))
  E <- array(t(dm[, sprintf("E[%d,%d]", rep(1:K, K), rep(1:K, each = K))]),
             c(K, K, nrow(dm)))
  rP <- vapply(seq_len(nrow(dm)), function(s) {
    r <- stats::cov2cor(G[, , s] + E[, , s])
    mean(abs(r[lower.tri(r)]))
  }, numeric(1))
  interval(l, "mean_abs_rP", rP)

  if (any(grepl("^communality", colnames(dm)))) {
    put(l, "communality_mean",
        mean(dm[, grep("^communality", colnames(dm))]))
    L <- draws_mean(fits[[l]]$draws, "loadings", traits = traits)
    loadings_rows[[l]] <- data.frame(fit = l, trait = traits,
                                     as.data.frame(unclass(L)),
                                     row.names = NULL)
  }

  lo_obj <- fits[[l]]$loo
  put(l, "elpd", lo_obj$estimates["elpd_loo", "Estimate"])
  put(l, "elpd_se", lo_obj$estimates["elpd_loo", "SE"])
  put(l, "p_loo", lo_obj$estimates["p_loo", "Estimate"])
  put(l, "pareto_k_above_0.7", sum(lo_obj$diagnostics$pareto_k > 0.7))
  put(l, "pareto_k_max", max(lo_obj$diagnostics$pareto_k))

  r <- fit_rows[fit_rows$fit == l, ]
  put(l, "min_ess", r$min_ess)
  put(l, "max_rhat", r$max_rhat)
  put(l, "ebfmi_min", r$ebfmi_min)
  put(l, "divergences", r$divergences)
  put(l, "treedepth", r$treedepth)
  put(l, "time_s", r$time_s)
}

## Size-prior parameters --------------------------------------------------------
# rho, sigma and the integration of each correlation matrix are summarised by
# R/opossum_size_shape.R in its own cache (the exported opossum12_ draws keep
# only G, E, h2, corrG and beta).

ss_cache <- function(fit)
  readRDS(file.path(cache_dir, sprintf("opossum_ss_loo_low_%s.rds", fit)))
size_fits <- c(`size-prior` = "rawsize", `shared-size-prior` = "rawshared")
for (l in names(size_fits)) {
  r <- ss_cache(size_fits[[l]])$rho
  r$variable <- sub("\\[1\\]$", "", r$variable)
  for (v in c("rho_G", "rho_E", "sigma_size_G", "sigma_size_E",
              "integration_G", "integration_E")) {
    put(l, v, r$mean[r$variable == v])
    put(l, paste0(v, "_low"), r$q2.5[r$variable == v])
    put(l, paste0(v, "_high"), r$q97.5[r$variable == v])
  }
}

## Wall time of the size priors against the raw fit of the same run -------------
# R/opossum_size_shape.R samples its fits side by side, so its times compare
# with one another but not with the sequential fits of R/opossum.R.

ss_rows <- read.csv("R/results/opossum_size_shape.csv")
ss_time <- function(fit) ss_rows$time_s[ss_rows$subset == "low" & ss_rows$fit == fit]
put("size-prior", "time_ratio_vs_raw_same_run", ss_time("rawsize") / ss_time("raw"))
put("shared-size-prior", "time_ratio_vs_raw_same_run",
    ss_time("rawshared") / ss_time("raw"))
put("size-prior", "time_s_same_run", ss_time("rawsize"))
put("shared-size-prior", "time_s_same_run", ss_time("rawshared"))
put("unstructured", "time_s_size_shape_run", ss_time("raw"))

## LKJ(4) against LKJ(2) in size and shape coordinates --------------------------

post_mean <- function(l, pattern) {
  dm <- posterior::as_draws_matrix(fits[[l]]$draws)
  colMeans(dm[, grep(pattern, colnames(dm)), drop = FALSE])
}
h2_2 <- post_mean("size-shape", "^h2\\[")
h2_4 <- post_mean("size-shape-lkj4", "^h2\\[")
r_2 <- post_mean("size-shape", "^corrG\\[")
r_4 <- post_mean("size-shape-lkj4", "^corrG\\[")
off_diag <- vapply(strsplit(gsub("corrG\\[|\\]", "", names(r_2)), ","),
                   function(i) i[1] != i[2], logical(1))
put("size-shape-lkj4", "h2_max_abs_diff_vs_lkj2",
    max(abs(h2_4 - h2_2[names(h2_4)])))
put("size-shape-lkj4", "corrG_max_abs_diff_vs_lkj2",
    max(abs(r_4[off_diag] - r_2[names(r_4)][off_diag])))

## Pairwise ELPD differences quoted in the text ---------------------------------
# loo_compare() gives each fit's difference from the best one; the difference
# between two other fits needs its own standard error, from the pointwise terms.

pairwise <- function(a, b) {
  d <- fits[[b]]$loo$pointwise[, "elpd_loo"] - fits[[a]]$loo$pointwise[, "elpd_loo"]
  put(sprintf("%s_vs_%s", b, a), "elpd_diff", sum(d))
  put(sprintf("%s_vs_%s", b, a), "se_diff", sqrt(length(d)) * stats::sd(d))
}
pairwise("unstructured", "size-shape")
pairwise("unstructured", "size-shape-lkj4")
pairwise("unstructured", "size-prior")
pairwise("unstructured", "shared-size-prior")

numbers <- do.call(rbind, rows)
write.csv(numbers, "R/results/opossum12_numbers.csv", row.names = FALSE)
write.csv(do.call(rbind, resolved_rows), "R/results/opossum12_resolved.csv",
          row.names = FALSE)
# fits differ in their number of factors: pad to the widest
width <- max(vapply(loadings_rows, ncol, 0L)) - 2L
loadings <- do.call(rbind, lapply(loadings_rows, function(d) {
  m <- as.matrix(d[, -(1:2), drop = FALSE])
  m <- cbind(m, matrix(NA_real_, nrow(m), width - ncol(m)))
  data.frame(d[, 1:2], `colnames<-`(m, paste0("factor", seq_len(width))))
}))
write.csv(loadings, "R/results/opossum12_loadings.csv", row.names = FALSE)

# the variable that reached the largest Rhat is a string, so it goes with the
# fit rows rather than the numeric table
cat("Largest Rhat per fit:\n")
print(fit_rows[, c("fit", "max_rhat", "max_rhat_variable")], row.names = FALSE)

## h2 under the two parametrisations -------------------------------------------

h2_summary <- function(l) {
  d <- posterior::as_draws_matrix(
    posterior::subset_draws(fits[[l]]$draws, variable = "h2"))
  data.frame(mean = colMeans(d),
             low = apply(d, 2, stats::quantile, 0.025, names = FALSE),
             high = apply(d, 2, stats::quantile, 0.975, names = FALSE))
}
v <- h2_summary("unstructured")
h <- h2_summary("unstructured-h2")
h2param <- data.frame(
  trait = traits,
  variance = sprintf("%.3f [%.3f, %.3f]", v$mean, v$low, v$high),
  h2_param = sprintf("%.3f [%.3f, %.3f]", h$mean, h$low, h$high),
  shift = h$mean - v$mean)
write.csv(h2param, "R/results/opossum12_h2param.csv", row.names = FALSE)
cat(sprintf("\nh2 parametrisation: largest shift %s by %.3f\n",
            traits[which.max(abs(h2param$shift))], max(abs(h2param$shift))))

## Predictive comparison --------------------------------------------------------

comparison <- as.data.frame(loo::loo_compare(lapply(fits, `[[`, "loo")))
# newer loo versions return the names as a `model` column, older ones as rows
fit_names <- if ("model" %in% names(comparison)) comparison$model else
  rownames(comparison)
comparison <- data.frame(fit = fit_names,
                         comparison[, c("elpd_diff", "se_diff", "elpd_loo",
                                        "p_loo")],
                         row.names = NULL)
write.csv(comparison, "R/results/opossum12_loo.csv", row.names = FALSE)

cat("\n")
print(numbers[numbers$fit %in% c("data", "prior"), ], row.names = FALSE,
      digits = 4)
cat("\n")
wide <- reshape(numbers[!numbers$fit %in% c("data", "prior"), ],
                idvar = "quantity", timevar = "fit", direction = "wide")
names(wide) <- sub("^value\\.", "", names(wide))
print(wide, row.names = FALSE, digits = 3)
cat("\n")
print(comparison, row.names = FALSE, digits = 3)
cat("\nWrote R/results/opossum12_{numbers,resolved,loadings,h2param,loo}.csv\n")

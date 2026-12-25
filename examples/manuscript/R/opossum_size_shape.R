# Opossum: raw traits against size-shape scores
#
# R/size_shape_mixing.R found that on strongly integrated simulated traits the
# unstructured animal model fitted to the raw traits shrinks h2 and the genetic
# correlations far below the truth, with clean diagnostics, while the same
# model fitted to size_shape() scores recovers them. This script asks whether
# the opossum shows the same disagreement between bases, on two subsets of 12
# of the 35 log cranial distances:
#
#   low-integration   the subset of R/opossum.R, chosen for a PC1 of 0.30
#   size-dominated    the 12 traits whose residual correlation matrix (after
#                     sex and age, animals complete on all 35) has the largest
#                     PC1 share, found by the same random search, which is the
#                     kind of data size_shape() is meant for
#
# Fits per subset: unstructured G on the raw traits (LKJ(2)), on the size-shape
# scores (LKJ(2) and LKJ(4), with prior_basis = "traits", so that each score
# has its own heritability prior instead of one pooled over size and shape), a
# factor G with three factors on the raw traits,
# and unstructured G on the raw traits under the size prior
# (correlation_prior = "size", stanimal >= 0.9.0). The size-shape draws are back-transformed to the
# trait scale. LOO is
# compared across bases with fit_loo(transform = ), which moves a size-shape
# fit's leave-one-individual-out terms to the trait scale (stanimal >=
# 0.8.3), alongside h2, the genetic correlations, and how far the two bases' G
# are from one another.
#
# Same sampler settings as R/opossum.R (4,000 iterations, 2,000 warm-up, four
# chains, seed 20261106). Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# MKL_NUM_THREADS=1. Run from the manuscript root:
#   Rscript R/opossum_size_shape.R
# Caches each fit's trait-scale draws as
# $STANIMAL_MS_CACHE/opossum_ss_<subset>_<fit>.rds and writes
# R/results/opossum_size_shape.csv and R/results/opossum_size_shape_traits.csv.

suppressMessages(library(stanimal))
stopifnot(utils::packageVersion("stanimal") >= "0.9.0")
cache_dir <- Sys.getenv("STANIMAL_MS_CACHE", path.expand("~/.cache/stanimal-manuscript"))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
smoke <- "--smoke" %in% commandArgs(trailingOnly = TRUE)
iter <- if (smoke) 60L else 4000L
warmup <- if (smoke) 30L else 2000L
chains <- 4L

## Subsets ----------------------------------------------------------------------

traits35 <- setdiff(names(opossum), c("id", "sex", "age"))
ok35 <- stats::complete.cases(opossum[traits35]) & !is.na(opossum$sex) &
  !is.na(opossum$age)
log35 <- log(opossum[ok35, traits35])
resid35 <- sapply(traits35, function(trait)
  stats::residuals(stats::lm(log35[[trait]] ~ sex + age, data = opossum[ok35, ])))
R35 <- stats::cor(resid35)
pc1_share <- function(set) {
  ev <- eigen(R35[set, set], symmetric = TRUE, only.values = TRUE)$values
  ev[1] / sum(ev)
}

low <- readLines("R/results/opossum12_traits.txt")
set.seed(20261111)
best <- -Inf
for (i in 1:50000) {
  set <- sample(traits35, 12L)
  share <- pc1_share(set)
  if (share > best) { best <- share; high <- sort(set) }
}
subsets <- list(low = low, high = high)
describe <- function(set) {
  r <- R35[set, set][lower.tri(diag(12))]
  c(pc1 = pc1_share(set), mean_abs_r = mean(abs(r)),
    condition = {
      ev <- eigen(R35[set, set], only.values = TRUE)$values
      max(ev) / min(ev)
    })
}
print(round(sapply(subsets, describe), 3))
write.csv(data.frame(subset = rep(names(subsets), each = 12),
                     trait = unlist(subsets)),
          "R/results/opossum_size_shape_traits.csv", row.names = FALSE)

## Fits -------------------------------------------------------------------------

# prior_basis is passed only by the arm that sets it, so every other arm gets
# the default of its model (the rotated basis for unstructured LKJ fits).
basis_arg <- function(arm)
  if (is.null(arm$prior_basis)) list() else list(prior_basis = arm$prior_basis)
fits <- list(raw = list(basis = "raw", lkj_prior = 2),
             # the default up to stanimal 0.9.1: LKJ and beta priors on the traits
             rawtraits = list(basis = "raw", lkj_prior = 2,
                              prior_basis = "traits"),
             ss = list(basis = "ss", lkj_prior = 2, prior_basis = "traits"),
             ssLKJ4 = list(basis = "ss", lkj_prior = 4,
                           prior_basis = "traits"),
             rawfactorM3 = list(basis = "raw", lkj_prior = 2,
                                genetic_structure = "factor", n_factors = 3L),
             # one size factor per correlation matrix, loadings pooled around
             # a mean loading, plus an LKJ(2) remainder
             rawsize = list(basis = "raw", lkj_prior = 2,
                            correlation_prior = "size"))
tasks <- expand.grid(subset = names(subsets), fit = names(fits),
                     stringsAsFactors = FALSE)
# The size-shape fits had the default prior basis up to stanimal 0.10.0; the
# suffix keeps those caches from being read as the current ones.
prior_tag <- function(fit) if (fits[[fit]]$basis == "ss") "-traits" else ""
cache_file <- function(t)
  file.path(cache_dir, sprintf("%sopossum_ss_loo_%s_%s%s.rds", if (smoke) "smoke_" else "",
                               t$subset, t$fit, prior_tag(t$fit)))

data_for <- function(set) {
  dat <- opossum
  dat[set] <- log(dat[set])
  ok <- stats::complete.cases(dat[set]) & !is.na(dat$sex) & !is.na(dat$age)
  dat <- dat[ok, ]
  Y <- as.matrix(dat[set]); rownames(Y) <- dat$id
  list(Y = Y, X = stats::model.matrix(~ sex + age, data = dat),
       A = opossum_grm[dat$id, dat$id])
}

run_task <- function(t) {
  set <- subsets[[t$subset]]
  d <- data_for(set)
  e <- eigen(d$A, symmetric = TRUE)
  spec <- fits[[t$fit]]
  ss <- if (spec$basis == "ss") size_shape(d$Y) else NULL
  response <- if (is.null(ss)) d$Y else ss$scores
  elapsed <- system.time(
    fit <- suppressWarnings(do.call(lmm_animal, c(list(
      response, d$X, d$A, lkj_prior = spec$lkj_prior, iter = iter,
      warmup = warmup, chains = chains, cores = chains, refresh = 0,
      seed = 20261106L, eigen_A = list(Q = e$vectors, lambda = e$values),
      show_messages = FALSE,
      genetic_structure = spec$genetic_structure %||% "unstructured",
      n_factors = spec$n_factors,
      correlation_prior = spec$correlation_prior %||% "lkj"),
      basis_arg(spec)))))[["elapsed"]]
  rho <- NULL
  if (!is.null(spec$correlation_prior)) {
    reported <- fit$metadata()$stan_variables
    rho <- posterior::summarise_draws(
      fit$draws(intersect(c("rho_G", "rho_E", "sigma_size_G", "sigma_size_E",
                            "size_loadings_G", "size_loadings_E",
                            "integration_G",
                            "integration_E"), reported)),
      "mean", ~posterior::quantile2(.x, c(0.025, 0.975)), "ess_bulk", "rhat")
  }
  K <- length(set)
  if (is.null(ss)) {
    G <- fit$draws("G"); E <- fit$draws("E")
    draws <- posterior::bind_draws(G, E)
  } else {
    d_ge <- fit$draws(c("G", "E"))
    per_chain <- lapply(seq_len(chains), function(ch) {
      m <- posterior::as_draws_matrix(posterior::subset_draws(d_ge, chain = ch))
      l <- to_draws_list(back_transform(m, ss))
      posterior::as_draws_array(posterior::merge_chains(
        posterior::bind_draws(l$G, l$E)))
    })
    draws <- do.call(posterior::bind_draws, c(per_chain, along = "chain"))
  }
  diagnostics <- fit$diagnostic_summary(quiet = TRUE)
  loo <- suppressWarnings(fit_loo(fit, eigen_A = list(Q = e$vectors,
                                                      lambda = e$values),
                                  transform = ss))
  saveRDS(list(draws = draws, traits = set, time_s = elapsed, loo = loo,
               rho = rho,
               divergences = sum(diagnostics$num_divergent),
               treedepth = sum(diagnostics$num_max_treedepth),
               ebfmi_min = min(diagnostics$ebfmi)),
          cache_file(t))
  invisible(TRUE)
}

pending <- tasks[!file.exists(vapply(seq_len(nrow(tasks)), function(i)
  cache_file(tasks[i, ]), character(1))), ]
cat(nrow(tasks), "fits,", nrow(pending), "to run\n")
if (nrow(pending)) {
  warm <- data_for(low)
  for (f in fits)
    invisible(suppressWarnings(do.call(lmm_animal, c(list(
      warm$Y[1:60, ], warm$X[1:60, ], warm$A[1:60, 1:60], iter = 20,
      warmup = 10, chains = 1, refresh = 0, seed = 1, show_messages = FALSE,
      genetic_structure = f$genetic_structure %||% "unstructured",
      n_factors = f$n_factors,
      correlation_prior = f$correlation_prior %||% "lkj"), basis_arg(f)))))
  status <- parallel::mclapply(seq_len(nrow(pending)), function(i)
    tryCatch(run_task(pending[i, ]), error = function(e)
      paste(pending$subset[i], pending$fit[i], conditionMessage(e))),
    mc.cores = nrow(pending), mc.preschedule = FALSE)
  failed <- Filter(is.character, status)
  if (length(failed)) { cat("Failed:\n"); cat(unlist(failed), sep = "\n") }
}

## Summary ---------------------------------------------------------------------

summarise_fit <- function(t) {
  x <- readRDS(cache_file(t))
  K <- length(x$traits)
  m <- posterior::as_draws_matrix(x$draws)
  g <- sprintf("G[%d,%d]", rep(seq_len(K), K), rep(seq_len(K), each = K))
  e <- sprintf("E[%d,%d]", rep(seq_len(K), K), rep(seq_len(K), each = K))
  Gd <- array(t(m[, g]), c(K, K, nrow(m)))
  Ed <- array(t(m[, e]), c(K, K, nrow(m)))
  h2 <- apply(Gd, 3, function(G) diag(G)) /
    apply(Gd + Ed, 3, function(P) diag(P))
  rG <- apply(Gd, 3, function(G) stats::cov2cor(G)[lower.tri(G)])
  lo <- apply(rG, 1, stats::quantile, 0.025); hi <- apply(rG, 1, stats::quantile, 0.975)
  ess <- posterior::summarise_draws(x$draws[, , g], ess_bulk = posterior::ess_bulk,
                                    rhat = posterior::rhat)
  list(G = apply(Gd, 1:2, mean), h2 = rowMeans(h2), rG = rowMeans(rG),
       row = data.frame(subset = t$subset, fit = t$fit,
                        h2_mean = mean(rowMeans(h2)),
                        h2_min = min(rowMeans(h2)), h2_max = max(rowMeans(h2)),
                        mean_abs_rG = mean(abs(colMeans(t(rG)))),
                        mean_rG = mean(rowMeans(rG)),
                        resolved = sum(lo > 0 | hi < 0),
                        min_ess_G = min(ess$ess_bulk, na.rm = TRUE),
                        max_rhat_G = max(ess$rhat, na.rm = TRUE),
                        divergences = x$divergences, treedepth = x$treedepth,
                        ebfmi_min = x$ebfmi_min, time_s = x$time_s,
                        elpd = x$loo$estimates["elpd_loo", "Estimate"],
                        pareto_k_high = sum(x$loo$diagnostics$pareto_k > 0.7)),
       pointwise = x$loo$pointwise[, "elpd_loo"])
}
results <- lapply(seq_len(nrow(tasks)), function(i) summarise_fit(tasks[i, ]))
rows <- do.call(rbind, lapply(results, `[[`, "row"))
# How far each fit's G is from the size-shape LKJ(2) fit of the same subset,
# relative to the latter, and the same for h2.
rows$G_rel_diff_vs_ss <- NA_real_; rows$h2_rel_diff_vs_ss <- NA_real_
for (s in names(subsets)) {
  ref <- results[[which(tasks$subset == s & tasks$fit == "ss")]]
  for (i in which(tasks$subset == s)) {
    rows$G_rel_diff_vs_ss[i] <- mean((results[[i]]$G - ref$G)^2) / mean(ref$G^2)
    rows$h2_rel_diff_vs_ss[i] <- mean((results[[i]]$h2 - ref$h2)^2) / mean(ref$h2^2)
  }
}
sub_desc <- t(sapply(subsets, describe))
rows <- cbind(rows, sub_desc[rows$subset, , drop = FALSE])
# Every fit's terms are on the trait scale, so within a subset they compare
# directly: the difference from the best fit and its standard error.
rows$elpd_diff <- NA_real_; rows$se_diff <- NA_real_
for (s in names(subsets)) {
  idx <- which(tasks$subset == s)
  best <- idx[which.max(rows$elpd[idx])]
  for (i in idx) {
    d <- results[[i]]$pointwise - results[[best]]$pointwise
    rows$elpd_diff[i] <- sum(d)
    rows$se_diff[i] <- sqrt(length(d)) * stats::sd(d)
  }
}
rows$rho_G <- rows$integration_G <- rows$integration_E <- NA_real_
for (i in seq_len(nrow(tasks))) {
  r <- readRDS(cache_file(tasks[i, ]))$rho
  if (!is.null(r)) {
    rows$rho_G[i] <- r$mean[r$variable == "rho_G"]
    rows$integration_G[i] <- r$mean[r$variable == "integration_G"]
    rows$integration_E[i] <- r$mean[r$variable == "integration_E"]
    cat(t(tasks[i, ]), "\n"); print(r)
  }
}
if (!smoke) write.csv(rows, "R/results/opossum_size_shape.csv", row.names = FALSE)
options(width = 200)
print(rows, digits = 3, row.names = FALSE)

## The size-shape fits of the worked example -----------------------------------
# The low subset is the trait set of R/opossum.R, and its raw unstructured and
# three-factor fits here are the same fits as there (same data, priors and
# seed, identical elpd). The two size-shape fits and the size-prior fit of
# that subset are therefore
# written in R/opossum.R's format, as $STANIMAL_MS_CACHE/opossum12_<label>.rds
# with trait-scale G, E, h2 and corrG, and as rows of
# R/results/opossum12_ss_fits.csv with the columns of opossum12_fits.csv, so
# that R/opossum_numbers.R and R/opossum_figures.R treat them like the others.

if (!smoke) {
  K <- length(low)
  ss_rows <- list()
  export <- c(ss = "size-shape", ssLKJ4 = "size-shape-lkj4",
              rawsize = "size-prior")
  for (id in names(export)) {
    f <- export[[id]]
    x <- readRDS(cache_file(list(subset = "low", fit = id)))
    a <- posterior::as_draws_array(x$draws)
    m <- posterior::as_draws_matrix(a)
    idx <- sprintf("[%d,%d]", rep(seq_len(K), K), rep(seq_len(K), each = K))
    G <- m[, paste0("G", idx)]; E <- m[, paste0("E", idx)]
    dG <- G[, sprintf("G[%d,%d]", 1:K, 1:K)]
    dE <- E[, sprintf("E[%d,%d]", 1:K, 1:K)]
    h2 <- dG / (dG + dE)
    colnames(h2) <- sprintf("h2[%d]", 1:K)
    i <- rep(seq_len(K), K); j <- rep(seq_len(K), each = K)
    corrG <- G / sqrt(dG[, i] * dG[, j])
    colnames(corrG) <- paste0("corrG", idx)
    # as_draws_matrix keeps the draw order (chain by chain), so the chain
    # structure can be restored from the source array
    extra <- posterior::as_draws_array(array(
      unclass(posterior::as_draws_matrix(cbind(h2, corrG))),
      c(posterior::niterations(a), posterior::nchains(a), ncol(h2) + ncol(corrG)),
      dimnames = list(NULL, NULL, c(colnames(h2), colnames(corrG)))))
    draws <- posterior::bind_draws(a, extra)
    saveRDS(list(draws = draws, loo = x$loo,
                 diagnostics = list(num_divergent = x$divergences,
                                    num_max_treedepth = x$treedepth,
                                    ebfmi = x$ebfmi_min),
                 time_s = x$time_s),
            file.path(cache_dir, sprintf("opossum12_%s.rds", f)))

    s <- posterior::summarise_draws(
      posterior::subset_draws(draws, variable = c("G", "E", "h2", "corrG")),
      "rhat", "ess_bulk")
    s <- s[is.finite(s$rhat), ]
    hm <- colMeans(h2)
    lower <- which(lower.tri(diag(K)))
    rg_means <- colMeans(corrG[, paste0("corrG", idx)[lower]])
    loo_obj <- x$loo
    ss_rows[[f]] <- data.frame(
      fit = f, h2_mean = mean(hm), h2_min = min(hm), h2_max = max(hm),
      communality = NA_real_, corrG_mean_abs = mean(abs(rg_means)),
      elpd = loo_obj$estimates["elpd_loo", "Estimate"],
      pareto_k_high = sum(loo_obj$diagnostics$pareto_k > 0.7),
      pareto_k_max = max(loo_obj$diagnostics$pareto_k),
      min_ess = min(s$ess_bulk[startsWith(s$variable, "G[")]),
      max_rhat = max(s$rhat), max_rhat_variable = s$variable[which.max(s$rhat)],
      ebfmi_min = x$ebfmi_min, treedepth = x$treedepth,
      divergences = x$divergences, time_s = x$time_s)
  }
  write.csv(do.call(rbind, ss_rows), "R/results/opossum12_ss_fits.csv",
            row.names = FALSE)
  print(do.call(rbind, ss_rows), digits = 3, row.names = FALSE)
}

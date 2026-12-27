# Does the size-shape basis mix better under strong integration?
#
# size_shape() rewrites the traits as size (their mean) and orthogonal shape
# axes. The model is the same in either basis, but the sampler sees different
# parameters, and the package documentation says a size-dominated G is a long,
# thin ridge that samples slowly on the raw traits. This script measures that.
#
# Per replicate, G is drawn with random_covariance(method = "factor") at a fixed
# integration (relative eigenvalue variance), so it has a size axis. E depends on
# the design:
#   shared   E is drawn as G, at the same integration, so G and P have similar
#            shapes and size and shape are about equally heritable
#   G_only   E is an unstructured LKJ(2) draw with no size axis, as in
#            R/recovery_simulation.R, so size is far more heritable than shape
#            (medians 0.76 and 0.23 at integration 0.2, 0.84 and 0.11 at 0.6)
# Genetic variances are uniform
# on (0.25, 0.6) and residual on (0.6, 1.0), on the pedigree and fixed-effect
# design of R/recovery_simulation.R (five generations of 120, 12 traits). The
# same data are fitted three ways, all unstructured G and E with the default
# sampler settings and the same seed:
#
#   raw          lmm_animal(Y, X, A), lkj_prior = 2, the default prior basis
#   raw traits   the same with prior_basis = "traits", the default up to
#                stanimal 0.9.1
#   ss           lmm_animal(size_shape(Y)$scores, X, A), lkj_prior = 2 and
#                prior_basis = "traits", so that each score has its own beta
#                prior on the heritability and the LKJ prior acts on the
#                scores. The default prior would pool the heritabilities of
#                size and shape and rotate the scores back to nearly the
#                axes of the raw fit
#   ss pooled    the scores with that default prior, to measure what the common
#                heritability costs when size and shape differ in it
#   ss LKJ(4)    the same with lkj_prior = 4, the larger shrinkage the Methods
#                suggests for the size-shape basis
#   raw factor   lmm_animal(Y, X, A, genetic_structure = "factor",
#                n_factors = 3): whether a low-rank G on the raw traits avoids
#                what goes wrong with the unstructured one
#   raw size     lmm_animal(Y, X, A, correlation_prior = "size"): one size
#                factor per correlation matrix, loadings pooled around a mean
#                loading the data estimate, plus an LKJ(2) remainder
#
# Mixing is compared on the trait scale, so the three arms are measured on the
# same quantities: the size-shape draws are back-transformed chain by chain and
# the ESS is computed with the chain structure kept. Per fit: minimum and
# median bulk and tail ESS over the 78 unique entries of G, the 66 genetic
# correlations and the 12 heritabilities; ESS per second and per 1,000
# gradient evaluations; largest Rhat; divergences, max-treedepth hits, E-BFMI
# and step size; and relative MSE of G, corrG and h2 against the truth, since
# the priors differ between bases.
#
# Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1.
# Run from the manuscript root:
#   Rscript R/size_shape_mixing.R --reps 20 --parallel 30
# Smoke test:
#   Rscript R/size_shape_mixing.R --reps 1 --parallel 3 --iter 60 --warmup 30 \
#     --chains 2 --levels 60
# --levels takes integration levels in percent, comma separated (default
# 20,60). --arms takes arm ids (raw, rawtraits, ss, ssLKJ4, rawfactorM3, rawsize, sspooled;
# default all). --suffix appends to every output name, so a run
# with other arms does not overwrite the results the manuscript reads.
# --n_breed sets the animals per generation (default 120, so N = 600); any
# other value writes its own cache and size_shape_mixing_n<N> outputs, for
# checking whether the raw fit's bias shrinks with more data. Fits are cached in $STANIMAL_MS_CACHE/size_shape_mixing/. Writes
# size_shape_mixing{,_summary,_meta}.csv and R/figures/size_shape_mixing.{pdf,svg}
# (size_shape_mixing_G_only.{pdf,svg} for that design).
# --design shared (default) gives E a size axis at the integration of G, and
# --design G_only draws E from an LKJ(2) distribution, with no size axis. The first
# writes to R/results/ and the second to R/results/size_in_G_only/, unless --out
# names another folder, and each has its own cache.

suppressMessages(library(stanimal))
stopifnot(utils::packageVersion("stanimal") >= "0.9.0")

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1L]
}
n_reps   <- as.integer(arg_value("--reps", 20L))
parallel <- as.integer(arg_value("--parallel", 30L))
iter     <- as.integer(arg_value("--iter", 2000L))
warmup   <- as.integer(arg_value("--warmup", 1000L))
chains   <- as.integer(arg_value("--chains", 4L))
levels   <- as.numeric(strsplit(arg_value("--levels", "20,60"), ",")[[1]]) / 100
n_breed  <- as.integer(arg_value("--n_breed", 120L))
arm_ids  <- strsplit(arg_value(
  "--arms", "raw,rawtraits,ss,ssLKJ4,rawfactorM3,rawsize,sspooled"), ",")[[1]]
design   <- match.arg(arg_value("--design", "shared"), c("shared", "G_only"))
out_dir  <- arg_value("--out", if (design == "shared") "R/results" else "R/results/size_in_G_only")
force    <- "--force" %in% args
suffix   <- arg_value("--suffix", "")
tag      <- sprintf("iter%d_warmup%d_chains%d", iter, warmup, chains)
n_individuals <- 5L * n_breed
prefix   <- if (n_breed == 120L) "" else sprintf("n%d_", n_individuals)
out_name <- if (n_breed == 120L) "size_shape_mixing" else
  sprintf("size_shape_mixing_n%d", n_individuals)
out_name <- paste0(out_name, suffix)

cache_dir <- file.path(Sys.getenv("STANIMAL_MS_CACHE",
                                  path.expand("~/.cache/stanimal-manuscript")),
                       paste0("size_shape_mixing_", design))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("R/figures", showWarnings = FALSE)

source("R/recovery_simulation.R")   # n_traits, traits

## Simulation -------------------------------------------------------------------

simulate_integrated <- function(level, rep, n_breed = 120L) {
  seed <- 20261500L + as.integer(round(100 * level)) * 100L + rep
  set.seed(seed)
  n_gen <- 5L
  ped <- data.frame(id = seq_len(n_gen * n_breed),
                    sire = NA_integer_, dam = NA_integer_,
                    sex = NA_character_, stringsAsFactors = FALSE)
  ped$sex[seq_len(n_breed)] <- sample(rep(c("M", "F"), each = n_breed / 2))
  for (g in 2:n_gen) {
    kids <- ((g - 1) * n_breed + 1):(g * n_breed)
    pool <- ped[ped$id < min(kids), ]
    ped$sire[kids] <- sample(pool$id[pool$sex == "M"], n_breed, TRUE)
    ped$dam[kids]  <- sample(pool$id[pool$sex == "F"], n_breed, TRUE)
    ped$sex[kids]  <- sample(c("M", "F"), n_breed, TRUE)
  }
  A <- makeA(ped)
  G <- random_covariance(n_traits, min_var = 0.25, max_var = 0.6,
                         method = "factor", integration = level,
                         trait_names = traits)
  E <- if (design == "shared")
    random_covariance(n_traits, min_var = 0.6, max_var = 1.0, method = "factor",
                      integration = level, trait_names = traits) else
    random_covariance(n_traits, min_var = 0.6, max_var = 1.0, method = "lkj",
                      lkj_prior = 2, trait_names = traits)
  n <- nrow(A)
  X <- cbind(Intercept = 1, sex = rbinom(n, 1, 0.5),
             age = round(rnorm(n, 3, 0.5), 2))
  B <- rbind(rep(10, n_traits),
             seq(-1, 1.5, length.out = n_traits),
             seq(-0.4, 0.7, length.out = n_traits))
  Y <- X %*% B +
    t(chol(A)) %*% matrix(rnorm(n * n_traits), n) %*% chol(G) +
    matrix(rnorm(n * n_traits), n) %*% chol(E)
  colnames(Y) <- traits
  list(Y = Y, X = X, A = A, G = G, E = E, seed = seed)
}

## Fits -------------------------------------------------------------------------

# prior_basis is passed only by the arm that sets it, so every other arm gets
# the default of its model (the rotated basis for unstructured LKJ fits).
basis_arg <- function(arm)
  if (is.null(arm$prior_basis)) list() else list(prior_basis = arm$prior_basis)
arms <- list(raw = list(basis = "raw", lkj_prior = 2),
             # the default up to stanimal 0.9.1: LKJ and beta priors on the traits
             "raw traits" = list(basis = "raw", lkj_prior = 2,
                                 prior_basis = "traits"),
             "ss" = list(basis = "ss", lkj_prior = 2, prior_basis = "traits"),
             "ss LKJ(4)" = list(basis = "ss", lkj_prior = 4,
                                prior_basis = "traits"),
             "raw factor M3" = list(basis = "raw", lkj_prior = 2,
                                    genetic_structure = "factor",
                                    n_factors = 3L),
             "raw size" = list(basis = "raw", lkj_prior = 2,
                               correlation_prior = "size"),
             "ss pooled" = list(basis = "ss", lkj_prior = 2,
                                prior_basis = "phenotypic"))
arm_id <- function(a) gsub("[^A-Za-z0-9]", "", a)
stopifnot("raw" %in% arm_ids, all(arm_ids %in% arm_id(names(arms))))
arms <- arms[arm_id(names(arms)) %in% arm_ids]

tasks <- expand.grid(level = levels, rep = seq_len(n_reps), arm = names(arms),
                     stringsAsFactors = FALSE)
# The size-shape fits had the default prior basis up to stanimal 0.10.0; the
# suffix keeps those caches from being read as the current ones.
prior_tag <- function(arm)
  if (arms[[arm]]$basis == "ss" && arms[[arm]]$prior_basis == "traits") "-traits" else ""
task_file <- function(t)
  file.path(cache_dir, sprintf("%sint%02d_rep%02d_%s%s_%s.rds", prefix,
                               round(100 * t$level), t$rep, arm_id(t$arm),
                               prior_tag(t$arm), tag))

relative_mse <- function(estimate, truth)
  mean((estimate - truth)^2) / mean(truth^2)
lower_pairs <- which(lower.tri(diag(n_traits), diag = TRUE), arr.ind = TRUE)
upper_pairs <- which(upper.tri(diag(n_traits)), arr.ind = TRUE)
upper_pairs <- upper_pairs[order(upper_pairs[, 1], upper_pairs[, 2]), ]
g_names <- sprintf("G[%d,%d]", lower_pairs[, 1], lower_pairs[, 2])
r_names <- sprintf("corrG[%d,%d]", upper_pairs[, 1], upper_pairs[, 2])
h_names <- sprintf("h2[%d]", seq_len(n_traits))

# Trait-scale draws of G, corrG and h2 as a draws_array with the chains kept.
trait_scale_draws <- function(fit, ss) {
  if (is.null(ss)) {
    return(posterior::subset_draws(fit$draws(c("G", "corrG", "h2")),
                                   variable = c(g_names, r_names, h_names)))
  }
  d <- fit$draws(c("G", "E"))
  per_chain <- lapply(seq_len(posterior::nchains(d)), function(ch) {
    m <- posterior::as_draws_matrix(posterior::subset_draws(d, chain = ch))
    l <- to_draws_list(back_transform(m, ss))
    out <- do.call(posterior::bind_draws, unname(l[c("G", "corrG", "h2")]))
    posterior::as_draws_array(posterior::merge_chains(out))
  })
  d <- do.call(posterior::bind_draws, c(per_chain, along = "chain"))
  posterior::subset_draws(d, variable = c(g_names, r_names, h_names))
}

# The truth in the basis the sampler sees: the size-shape map applied to G.
basis_summary <- function(S, map) {
  if (!is.null(map)) S <- map %*% S %*% t(map)
  R <- stats::cov2cor(S)
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  c(max_abs_r = max(abs(R[upper.tri(R)])), mean_abs_r = mean(abs(R[upper.tri(R)])),
    condition = max(ev) / min(ev))
}

run_task <- function(t) {
  sim <- simulate_integrated(t$level, t$rep, n_breed)
  arm <- arms[[t$arm]]
  eig <- eigen(sim$A, symmetric = TRUE)
  eigen_A <- list(Q = eig$vectors, lambda = eig$values)
  ss <- NULL; map <- NULL; response <- sim$Y
  if (arm$basis == "ss") {
    ss <- size_shape(sim$Y)
    response <- ss$scores
    map <- t(cbind(rep(1 / n_traits, n_traits), ss$loadings[, -1L]))
  }
  elapsed <- system.time(
    fit <- suppressWarnings(do.call(lmm_animal, c(list(
      response, sim$X, sim$A, lkj_prior = arm$lkj_prior, iter = iter,
      warmup = warmup, chains = chains, cores = chains, refresh = 0,
      seed = sim$seed, eigen_A = eigen_A, show_messages = FALSE,
      genetic_structure = arm$genetic_structure %||% "unstructured",
      n_factors = arm$n_factors,
      correlation_prior = arm$correlation_prior %||% "lkj"),
      basis_arg(arm)))))[["elapsed"]]

  d <- trait_scale_draws(fit, ss)
  s <- posterior::summarise_draws(d, ess_bulk = posterior::ess_bulk,
                                  ess_tail = posterior::ess_tail,
                                  rhat = posterior::rhat,
                                  ~posterior::quantile2(.x, c(0.025, 0.975)))
  q_lo <- stats::setNames(s$q2.5, s$variable)
  q_hi <- stats::setNames(s$q97.5, s$variable)
  group <- ifelse(startsWith(s$variable, "G["), "G",
                  ifelse(startsWith(s$variable, "corrG"), "corrG", "h2"))
  ess_cols <- unlist(lapply(c("G", "corrG", "h2"), function(g) {
    i <- group == g
    stats::setNames(c(min(s$ess_bulk[i]), stats::median(s$ess_bulk[i]),
                      min(s$ess_tail[i]), max(s$rhat[i])),
                    paste0(g, c("_min_ess_bulk", "_med_ess_bulk",
                                "_min_ess_tail", "_max_rhat")))
  }))

  means <- colMeans(posterior::as_draws_matrix(d))
  G_hat <- matrix(0, n_traits, n_traits)
  G_hat[lower_pairs] <- means[g_names]
  G_hat[lower_pairs[, 2:1]] <- means[g_names]
  r_true <- stats::cov2cor(sim$G)[upper_pairs]
  h_true <- diag(sim$G) / diag(sim$G + sim$E)

  # Integration (relative eigenvalue variance) of the truth, and the
  # size prior's estimates where the arm has one.
  integration <- function(S) {
    ev <- eigen(stats::cov2cor(S), symmetric = TRUE, only.values = TRUE)$values
    sum((ev - 1)^2) / n_traits / (n_traits - 1)
  }
  rho_means <- if (is.null(arm$correlation_prior))
    c(rho_G = NA, rho_E = NA, integration_G = NA, integration_E = NA) else
    colMeans(posterior::as_draws_matrix(fit$draws(
      c("rho_G", "rho_E[1]", "integration_G", "integration_E"))))
  names(rho_means) <- c("rho_G_est", "rho_E_est", "integration_G_est",
                        "integration_E_est")

  times <- fit$time()$chains
  sampler <- fit$sampler_diagnostics(format = "draws_df")
  diagnostics <- fit$diagnostic_summary(quiet = TRUE)
  row <- data.frame(
    level = t$level, rep = t$rep, arm = t$arm, seed = sim$seed,
    t(ess_cols),
    max_rhat_model = max(fit$summary(c("G", "E"))$rhat, na.rm = TRUE),
    G_relative_mse = relative_mse(G_hat, sim$G),
    corrG_relative_mse = relative_mse(means[r_names], r_true),
    h2_relative_mse = relative_mse(means[h_names], h_true),
    # direction as well as size of the error, and whether the 95% intervals
    # contain the truth
    h2_mean_true = mean(h_true), h2_mean_est = mean(means[h_names]),
    abs_rG_mean_true = mean(abs(r_true)),
    abs_rG_mean_est = mean(abs(means[r_names])),
    h2_coverage = mean(q_lo[h_names] <= h_true & h_true <= q_hi[h_names]),
    corrG_coverage = mean(q_lo[r_names] <= r_true & r_true <= q_hi[r_names]),
    time_s = elapsed,
    chain_time_s = max(times$total),
    leapfrog = sum(sampler$n_leapfrog__),
    stepsize = mean(sampler$stepsize__),
    divergences = sum(diagnostics$num_divergent),
    max_treedepth = sum(diagnostics$num_max_treedepth),
    ebfmi_min = min(diagnostics$ebfmi),
    t(stats::setNames(basis_summary(sim$G, map),
                      c("G_basis_max_abs_r", "G_basis_mean_abs_r",
                        "G_basis_condition"))),
    t(stats::setNames(basis_summary(sim$E, map),
                      c("E_basis_max_abs_r", "E_basis_mean_abs_r",
                        "E_basis_condition"))),
    integration_G_true = integration(sim$G),
    integration_E_true = integration(sim$E),
    t(rho_means),
    G_pc1_share = {
      ev <- eigen(stats::cov2cor(sim$G), only.values = TRUE)$values
      ev[1] / sum(ev)
    })
  saveRDS(list(row = row), task_file(t))
  invisible(TRUE)
}

pending <- tasks[force | !file.exists(vapply(seq_len(nrow(tasks)), function(i)
  task_file(tasks[i, ]), character(1))), ]
cat(nrow(tasks), "fits,", nrow(pending), "to run,", parallel, "at a time,",
    chains, "chains each\n")

if (nrow(pending)) {
  # Compile in the parent so the forked workers find the model in the cache.
  warm <- simulate_integrated(levels[1], 1L)
  for (a in arms)
    invisible(suppressWarnings(do.call(lmm_animal, c(list(
      warm$Y[1:60, ], warm$X[1:60, ], warm$A[1:60, 1:60], iter = 20,
      warmup = 10, chains = 1, refresh = 0, seed = 1, show_messages = FALSE,
      genetic_structure = a$genetic_structure %||% "unstructured",
      n_factors = a$n_factors,
      correlation_prior = a$correlation_prior %||% "lkj"), basis_arg(a)))))
  RNGkind("L'Ecuyer-CMRG")
  status <- parallel::mclapply(seq_len(nrow(pending)), function(i) {
    t <- pending[i, ]
    tryCatch(run_task(t), error = function(e)
      sprintf("integration %.2f rep %d %s: %s", t$level, t$rep, t$arm,
              conditionMessage(e)))
  }, mc.cores = parallel, mc.preschedule = FALSE)
  failed <- Filter(is.character, status)
  if (length(failed)) {
    cat("Failed fits:\n"); cat(unlist(failed), sep = "\n")
  }
}

## Summary ---------------------------------------------------------------------

have <- file.exists(vapply(seq_len(nrow(tasks)), function(i)
  task_file(tasks[i, ]), character(1)))
if (!all(have))
  stop(sum(!have), " fits are missing; re-run to complete them.", call. = FALSE)
rows <- lapply(seq_len(nrow(tasks)), function(i) readRDS(task_file(tasks[i, ]))$row)
# Rows cached before the integration columns existed lack them.
columns <- unique(unlist(lapply(rows, names)))
rows <- do.call(rbind, lapply(rows, function(r) {
  r[setdiff(columns, names(r))] <- NA
  r[columns]
}))
rows$G_ess_per_s <- rows$G_min_ess_bulk / rows$chain_time_s
rows$G_ess_per_kgrad <- 1000 * rows$G_min_ess_bulk / rows$leapfrog
rows$corrG_ess_per_s <- rows$corrG_min_ess_bulk / rows$chain_time_s

# Paired against the raw fit of the same replicate.
key <- paste(rows$level, rows$rep)
raw <- rows[rows$arm == "raw", ]
ref <- raw[match(key, paste(raw$level, raw$rep)), ]
for (v in c("G_min_ess_bulk", "corrG_min_ess_bulk", "h2_min_ess_bulk",
            "G_ess_per_s", "G_ess_per_kgrad", "corrG_ess_per_s"))
  rows[[paste0(v, "_ratio")]] <- rows[[v]] / ref[[v]]
write.csv(rows, file.path(out_dir, sprintf("%s.csv", out_name)), row.names = FALSE)

q <- function(x) sprintf("%.3g [%.3g, %.3g]", stats::median(x), min(x), max(x))
summary_vars <- c("G_min_ess_bulk", "corrG_min_ess_bulk", "h2_min_ess_bulk",
                  "G_min_ess_tail", "G_ess_per_s", "G_ess_per_kgrad",
                  "chain_time_s", "stepsize", "G_max_rhat", "G_relative_mse",
                  "corrG_relative_mse", "h2_relative_mse", "h2_mean_true",
                  "h2_mean_est", "abs_rG_mean_true", "abs_rG_mean_est",
                  "h2_coverage", "corrG_coverage", "G_basis_max_abs_r",
                  "G_basis_condition", "E_basis_condition",
                  "G_min_ess_bulk_ratio", "corrG_min_ess_bulk_ratio",
                  "G_ess_per_s_ratio", "G_ess_per_kgrad_ratio",
                  "integration_G_true", "integration_G_est", "rho_G_est")
groups <- split(rows, list(rows$level, factor(rows$arm, names(arms))),
                drop = TRUE)
summary_table <- do.call(rbind, lapply(groups, function(d)
  data.frame(level = d$level[1], arm = d$arm[1], n = nrow(d),
             divergences = sum(d$divergences),
             max_treedepth = sum(d$max_treedepth),
             t(vapply(summary_vars, function(v) q(d[[v]]), "")),
             ss_better_G_ess_per_s = sum(d$G_ess_per_s_ratio > 1))))
write.csv(summary_table, file.path(out_dir, sprintf("%s_summary.csv", out_name)),
          row.names = FALSE)
write.csv(data.frame(design = design, stanimal = as.character(packageVersion("stanimal")),
                     cmdstan = as.character(cmdstanr::cmdstan_version()),
                     reps = n_reps, iter = iter, warmup = warmup,
                     chains = chains, levels = paste(levels, collapse = ","),
                     n_individuals = n_individuals, n_traits = n_traits,
                     seeds = "20261500 + 100 * round(100 * level) + rep"),
          file.path(out_dir, sprintf("%s_meta.csv", out_name)), row.names = FALSE)

options(width = 200)
cat("\nMedian [min, max] over", n_reps, "replicates per cell\n")
for (v in c("divergences", "max_treedepth", summary_vars,
            "ss_better_G_ess_per_s")) {
  cat(sprintf("\n%s\n", v))
  print(stats::setNames(summary_table[[v]],
                        paste(summary_table$level, summary_table$arm)))
}

suppressMessages(library(ggplot2))
plot_rows <- rows[rows$arm != "raw", ]
long <- rbind(
  data.frame(plot_rows[, c("level", "arm")], quantity = "min ESS of G",
             ratio = plot_rows$G_min_ess_bulk_ratio),
  data.frame(plot_rows[, c("level", "arm")], quantity = "min ESS of corrG",
             ratio = plot_rows$corrG_min_ess_bulk_ratio),
  data.frame(plot_rows[, c("level", "arm")], quantity = "ESS of G per second",
             ratio = plot_rows$G_ess_per_s_ratio))
long$level <- factor(sprintf("integration %.1f", long$level))
long$quantity <- factor(long$quantity, unique(long$quantity))
figure <- ggplot(long, aes(x = level, y = ratio, colour = arm)) +
  geom_hline(yintercept = 1, linetype = 2) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1,
                                             dodge.width = 0.6),
             alpha = 0.6, size = 1.2) +
  stat_summary(fun = stats::median, geom = "point", shape = 95, size = 10,
               position = position_dodge(width = 0.6)) +
  scale_y_log10() +
  facet_wrap(~quantity, nrow = 1) +
  labs(x = NULL, y = "size-shape / raw, same replicate", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
figure_name <- paste0(out_name, if (design == "G_only") "_G_only" else "")
ggsave(sprintf("R/figures/%s.pdf", figure_name), figure, width = 10, height = 4)
ggsave(sprintf("R/figures/%s.svg", figure_name), figure, width = 10, height = 4)
cat(sprintf("\nWrote %s/%s{,_summary,_meta}.csv and R/figures/%s.{pdf,svg}\n",
            out_dir, out_name, figure_name))

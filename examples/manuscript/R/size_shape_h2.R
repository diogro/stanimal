# Should the heritabilities of size and shape be shrunk toward a common value?
#
# R/size_shape_mixing.R draws G and E at the same integration, so the true
# heritabilities of size and of shape are almost equal in its data (they differ
# by at most 0.017) and a prior that pools them cannot lose. Here they are set.
#
# The design is that of R/size_shape_mixing.R (12 traits, 600 individuals, same
# pedigrees, fixed effects and seeds). G and E are drawn as there and rescaled by
#   M = s J + c C,   J = 11'/K,   C = I - J,
# which multiplies size (the mean of the traits) by s and every deviation from
# size by c. The factors are chosen so that G holds the wanted share of the
# phenotypic variance of size and of the total variance of shape, while both
# phenotypic variances and the correlations among scores within G and within E
# stay as drawn. G and P then differ in shape whenever the two shares differ.
#
# Patterns (heritability of size / of shape):
#   equal   0.35 / 0.35, the control, where pooling is right
#   size    0.50 / 0.20
#   shape   0.20 / 0.50
# Arms, all unstructured with LKJ(2):
#   raw        the traits, default prior
#   ss pooled  size and shape scores, default prior (heritabilities of the axes
#              shrunk toward a common value)
#   ss indep   size and shape scores, prior_basis = "traits" (one beta prior per
#              score)
#
#   Rscript R/size_shape_h2.R --reps 20 --parallel 60
# Smoke test:
#   Rscript R/size_shape_h2.R --reps 1 --parallel 9 --iter 100 --warmup 50 \
#     --chains 2 --levels 60 --suffix _smoke
# Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1. Fits are cached in
# $STANIMAL_MS_CACHE/size_shape_h2/. Writes
# R/results/size_shape_h2{,_summary,_meta}.csv.

suppressMessages(library(stanimal))
stopifnot(utils::packageVersion("stanimal") >= "0.10.0")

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
suffix   <- arg_value("--suffix", "")
tag      <- sprintf("iter%d_warmup%d_chains%d", iter, warmup, chains)
out      <- file.path("R/results", paste0("size_shape_h2", suffix))

cache_dir <- file.path(Sys.getenv("STANIMAL_MS_CACHE",
                                  path.expand("~/.cache/stanimal-manuscript")),
                       "size_shape_h2")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("R/results", showWarnings = FALSE)

source("R/recovery_simulation.R")   # n_traits, traits

patterns <- list(equal = c(size = 0.35, shape = 0.35),
                 size  = c(size = 0.50, shape = 0.20),
                 shape = c(size = 0.20, shape = 0.50))
arms <- list("raw"       = list(basis = "raw", prior_basis = "phenotypic"),
             "ss pooled" = list(basis = "ss",  prior_basis = "phenotypic"),
             "ss indep"  = list(basis = "ss",  prior_basis = "traits"))

## Simulation -------------------------------------------------------------------

J <- matrix(1 / n_traits, n_traits, n_traits)
C <- diag(n_traits) - J
# K^2 times the variance of size (the mean of the traits), and the total variance
# of the deviations from size. The K^2 cancels in a heritability.
size_var  <- function(S) sum(S)
shape_var <- function(S) sum(diag(S)) - sum(S) / n_traits
axis_h2 <- function(G, E)
  c(size = size_var(G) / size_var(G + E), shape = shape_var(G) / shape_var(G + E))

rescale <- function(S, P, share) {
  M <- sqrt(share[["size"]] * size_var(P) / size_var(S)) * J +
    sqrt(share[["shape"]] * shape_var(P) / shape_var(S)) * C
  S <- M %*% S %*% M
  dimnames(S) <- list(traits, traits)
  (S + t(S)) / 2
}

simulate_axes <- function(level, pattern, rep, n_breed = 120L) {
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
  G0 <- random_covariance(n_traits, min_var = 0.25, max_var = 0.6,
                          method = "factor", integration = level,
                          trait_names = traits)
  E0 <- random_covariance(n_traits, min_var = 0.6, max_var = 1.0,
                          method = "factor", integration = level,
                          trait_names = traits)
  h2 <- patterns[[pattern]]
  G <- rescale(G0, G0 + E0, h2)
  E <- rescale(E0, G0 + E0, 1 - h2)
  stopifnot(max(abs(axis_h2(G, E) - h2)) < 1e-8)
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

tasks <- expand.grid(level = levels, pattern = names(patterns),
                     rep = seq_len(n_reps), arm = names(arms),
                     stringsAsFactors = FALSE)
task_file <- function(t)
  file.path(cache_dir, sprintf("int%02d_%s_rep%02d_%s_%s.rds",
                               round(100 * t$level), t$pattern, t$rep,
                               gsub(" ", "", t$arm), tag))

relative_mse <- function(estimate, truth)
  mean((estimate - truth)^2) / mean(truth^2)
idx <- expand.grid(i = seq_len(n_traits), j = seq_len(n_traits))
full_names <- function(v) sprintf("%s[%d,%d]", v, idx$i, idx$j)
upper <- which(idx$i < idx$j)

# Draws of G and E on the scale of the traits, chain by chain, as an
# iterations x chains x (2 K^2) array.
trait_draws <- function(fit, ss) {
  vars <- c(full_names("G"), full_names("E"))
  d <- fit$draws(c("G", "E"))
  if (is.null(ss)) return(unclass(posterior::subset_draws(d, variable = vars)))
  per_chain <- lapply(seq_len(posterior::nchains(d)), function(ch) {
    m <- posterior::as_draws_matrix(posterior::subset_draws(d, chain = ch))
    l <- to_draws_list(back_transform(m, ss))
    out <- do.call(posterior::bind_draws, unname(l[c("G", "E")]))
    unclass(posterior::as_draws_matrix(posterior::subset_draws(
      posterior::merge_chains(out), variable = vars)))
  })
  out <- array(NA_real_, c(nrow(per_chain[[1]]), length(per_chain), length(vars)),
               list(NULL, NULL, vars))
  for (ch in seq_along(per_chain)) out[, ch, ] <- per_chain[[ch]][, vars]
  out
}

run_task <- function(t) {
  sim <- simulate_axes(t$level, t$pattern, t$rep)
  arm <- arms[[t$arm]]
  eig <- eigen(sim$A, symmetric = TRUE)
  eigen_A <- list(Q = eig$vectors, lambda = eig$values)
  ss <- if (arm$basis == "ss") size_shape(sim$Y)
  fit <- suppressWarnings(lmm_animal(
    if (is.null(ss)) sim$Y else ss$scores, sim$X, sim$A, lkj_prior = 2,
    prior_basis = arm$prior_basis, iter = iter, warmup = warmup,
    chains = chains, cores = chains, refresh = 0, seed = sim$seed,
    eigen_A = eigen_A, show_messages = FALSE))
  loo <- suppressWarnings(fit_loo(fit, eigen_A = eigen_A, transform = ss))

  a <- trait_draws(fit, ss)
  gn <- full_names("G"); en <- full_names("E")
  rhat_G <- max(apply(a[, , gn], 3, posterior::rhat))
  ess_G  <- min(apply(a[, , gn], 3, posterior::ess_bulk))
  m <- matrix(a, ncol = dim(a)[3], dimnames = list(NULL, dimnames(a)[[3]]))
  g <- m[, gn]; p <- g + m[, en]
  on <- which(idx$i == idx$j)
  h <- g[, on] / p[, on]
  sds <- sqrt(g[, on])
  r <- g[, upper] / (sds[, idx$i[upper]] * sds[, idx$j[upper]])
  shape_draws <- function(x) rowSums(x[, on]) - rowSums(x) / n_traits
  size_h  <- rowSums(g) / rowSums(p)
  shape_h <- shape_draws(g) / shape_draws(p)

  h_true <- diag(sim$G) / diag(sim$G + sim$E)
  r_true <- stats::cov2cor(sim$G)[as.matrix(idx[upper, ])]
  truth  <- axis_h2(sim$G, sim$E)
  covered <- function(x, true) {
    q <- apply(as.matrix(x), 2, stats::quantile, c(0.025, 0.975))
    mean(q[1, ] <= true & true <= q[2, ])
  }
  diagnostics <- fit$diagnostic_summary(quiet = TRUE)
  row <- data.frame(
    level = t$level, pattern = t$pattern, rep = t$rep, arm = t$arm,
    seed = sim$seed,
    G_relative_mse = relative_mse(colMeans(g), as.vector(sim$G)),
    corrG_relative_mse = relative_mse(colMeans(r), r_true),
    h2_relative_mse = relative_mse(colMeans(h), h_true),
    h2_mean_true = mean(h_true), h2_mean_est = mean(h),
    abs_rG_mean_true = mean(abs(r_true)),
    abs_rG_mean_est = mean(abs(colMeans(r))),
    h2_coverage = covered(h, h_true), corrG_coverage = covered(r, r_true),
    size_h2_true = truth[["size"]], size_h2_est = mean(size_h),
    size_h2_covered = covered(size_h, truth[["size"]]),
    shape_h2_true = truth[["shape"]], shape_h2_est = mean(shape_h),
    shape_h2_covered = covered(shape_h, truth[["shape"]]),
    # how far apart the fit puts the two heritabilities, truth and estimate
    gap_true = truth[["size"]] - truth[["shape"]], gap_est = mean(size_h - shape_h),
    gap_covered = covered(size_h - shape_h, truth[["size"]] - truth[["shape"]]),
    elpd = loo$estimates["elpd_loo", "Estimate"],
    pareto_k_high = sum(loo$diagnostics$pareto_k > 0.7),
    G_min_ess_bulk = ess_G, G_max_rhat = rhat_G,
    leapfrog = sum(fit$sampler_diagnostics(format = "draws_df")$n_leapfrog__),
    chain_time_s = max(fit$time()$chains$total),
    divergences = sum(diagnostics$num_divergent),
    max_treedepth = sum(diagnostics$num_max_treedepth))
  saveRDS(list(row = row, G_mean = matrix(colMeans(g), n_traits), G = sim$G,
               E = sim$E, loo_pointwise = loo$pointwise[, "elpd_loo"]),
          task_file(t))
  invisible(TRUE)
}

done <- function() file.exists(vapply(seq_len(nrow(tasks)), function(i)
  task_file(tasks[i, ]), character(1)))
pending <- tasks[!done(), ]
cat(nrow(tasks), "fits,", nrow(pending), "to run,", parallel, "at a time,",
    chains, "chains each\n")

if (nrow(pending)) {
  # Compile in the parent so the forked workers find the models in the cache.
  warm <- simulate_axes(levels[1], "equal", 1L)
  for (b in c("phenotypic", "traits"))
    invisible(suppressWarnings(lmm_animal(
      warm$Y[1:60, ], warm$X[1:60, ], warm$A[1:60, 1:60], prior_basis = b,
      iter = 20, warmup = 10, chains = 1, refresh = 0, seed = 1,
      show_messages = FALSE)))
  RNGkind("L'Ecuyer-CMRG")
  status <- parallel::mclapply(seq_len(nrow(pending)), function(i) {
    t <- pending[i, ]
    tryCatch(run_task(t), error = function(e)
      sprintf("integration %.2f %s rep %d %s: %s", t$level, t$pattern, t$rep,
              t$arm, conditionMessage(e)))
  }, mc.cores = parallel, mc.preschedule = FALSE)
  failed <- Filter(is.character, status)
  if (length(failed)) {
    cat("Failed fits:\n"); cat(unlist(failed), sep = "\n")
  }
}
if (!all(done()))
  stop(sum(!done()), " fits are missing; re-run to complete them.", call. = FALSE)

## Summary ----------------------------------------------------------------------

rows <- do.call(rbind, lapply(seq_len(nrow(tasks)), function(i)
  readRDS(task_file(tasks[i, ]))$row))
rows$G_ess_per_kgrad <- 1000 * rows$G_min_ess_bulk / rows$leapfrog
key <- function(d) paste(d$level, d$pattern, d$rep)
pooled <- rows[rows$arm == "ss pooled", ]
ref <- pooled[match(key(rows), key(pooled)), ]
rows$lower_G_mse_than_pooled <- rows$G_relative_mse < ref$G_relative_mse
rows$elpd_minus_pooled <- rows$elpd - ref$elpd
write.csv(rows, paste0(out, ".csv"), row.names = FALSE)

med <- function(x) stats::median(x)
summary_rows <- do.call(rbind, lapply(
  split(rows, list(rows$arm, rows$pattern, rows$level), drop = TRUE),
  function(d) data.frame(
    integration = d$level[1], pattern = d$pattern[1], arm = d$arm[1],
    replicates = nrow(d), G_mse = med(d$G_relative_mse),
    corrG_mse = med(d$corrG_relative_mse), h2_mse = med(d$h2_relative_mse),
    lower_G_mse_than_pooled = sum(d$lower_G_mse_than_pooled),
    size_h2_true = med(d$size_h2_true), size_h2_est = med(d$size_h2_est),
    size_h2_rmse = sqrt(mean((d$size_h2_est - d$size_h2_true)^2)),
    size_h2_coverage = mean(d$size_h2_covered),
    shape_h2_true = med(d$shape_h2_true), shape_h2_est = med(d$shape_h2_est),
    shape_h2_rmse = sqrt(mean((d$shape_h2_est - d$shape_h2_true)^2)),
    shape_h2_coverage = mean(d$shape_h2_covered),
    gap_true = med(d$gap_true), gap_est = med(d$gap_est),
    gap_coverage = mean(d$gap_covered),
    h2_coverage = mean(d$h2_coverage), corrG_coverage = mean(d$corrG_coverage),
    rG_ratio = med(d$abs_rG_mean_est / d$abs_rG_mean_true),
    elpd_minus_pooled = med(d$elpd_minus_pooled),
    elpd_better_than_pooled = sum(d$elpd_minus_pooled > 0),
    G_ess_per_kgrad = med(d$G_ess_per_kgrad), max_rhat = max(d$G_max_rhat),
    divergences = sum(d$divergences))))
write.csv(summary_rows, paste0(out, "_summary.csv"), row.names = FALSE)
write.csv(data.frame(
  stanimal = as.character(utils::packageVersion("stanimal")),
  cmdstan = as.character(cmdstanr::cmdstan_version()), reps = n_reps,
  iter = iter, warmup = warmup, chains = chains,
  levels = paste(levels, collapse = ","), n_individuals = 600L,
  n_traits = n_traits,
  seeds = "20261500 + 100 * round(100 * level) + rep"),
  paste0(out, "_meta.csv"), row.names = FALSE)

options(width = 220)
print(summary_rows, digits = 3, row.names = FALSE)
cat("\nWrote ", out, "{,_summary,_meta}.csv\n", sep = "")

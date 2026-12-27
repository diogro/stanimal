# When do the different priors fail? One reference case, varied one condition
# at a time, with every prior fitted to the same data.
#
# Reference: 6 traits, 600 individuals in a five-generation pedigree, mean
# heritability 0.35, and a G with a size axis and an integration of 0.4. E also has
# a size axis at that integration (--design shared) or none (--design G_only).
# Varied, one at a time:
#   h2           0.05, 0.1, 0.2, 0.5
#   N            150, 300, 1,200 (the same five generations, smaller or larger)
#   K            2, 3, 12
#   integration  of G: 0 (no genetic correlations), 0.2, 0.6
# Weak data, a low heritability with 150 individuals: h2 = 0.05 and 0.1 with 6
# traits, and h2 = 0.05 with 12.
# Two cases built against a prior, each at h2 = 0.1 and 0.35:
#   opposed      G has one size axis and E a contrast between two halves of the
#                traits, so G and P have different shapes (against the default)
#   modules      G has two modules with negative correlations between them
#                (against the size prior)
# Arms:
#   default      lmm_animal(), LKJ(2) on the phenotypic axes
#   traits       prior_basis = "traits", LKJ(2) on the traits
#   size         correlation_prior = "size"
#   ss           the size and shape scores of size_shape(), LKJ(2) and an
#                independent flat prior on the heritability of each score,
#                back-transformed to the traits
#   iw_half      inverse-Wishart on G and E, V = I/2, nu = K
#   iw_small     inverse-Wishart on G and E, V = 0.02 I, nu = K - 1 + 0.002
# The inverse-Wishart fits use lmm_animal_gibbs(), whose scale matrix is nu V as
# in MCMCglmm, on traits scaled to unit residual standard deviation.
#
# Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1:
#   Rscript R/prior_limits.R --reps 20 --parallel 100
# --design shared (default) gives E a size axis at the integration of G, and
# --design G_only draws E from an LKJ(2) distribution, with no size axis. The first
# writes to R/results/ and the second to R/results/size_in_G_only/, unless --out
# names another folder, and each has its own cache.
# In the shared design E has an integration of 0.2 in the modules. The opposed cases
# have the same data in both designs.
# --arms takes arm names, comma separated (default all).
# Each fit uses one core. Fits are cached in $STANIMAL_MS_CACHE.
# Needs stanimal 0.10.0, with the V and nu arguments of lmm_animal_gibbs().
# Writes prior_limits{,_summary}.csv for every arm but ss, prior_limits_scores.csv for
# ss, with the heritabilities of size and shape, and prior_limits_meta.csv.

suppressMessages(library(stanimal))
stopifnot(utils::packageVersion("stanimal") >= "0.10.0",
          all(c("V", "nu") %in% names(formals(lmm_animal_gibbs))))
RNGkind("L'Ecuyer-CMRG")

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1L]
}
reps     <- as.integer(arg_value("--reps", 20L))
parallel <- as.integer(arg_value("--parallel", 4L))
iter     <- as.integer(arg_value("--iter", 2000L))
warmup   <- as.integer(arg_value("--warmup", 1000L))
chains   <- as.integer(arg_value("--chains", 4L))
gibbs_iter <- as.integer(arg_value("--gibbs-iter", 22000L))
case_ids <- arg_value("--cases", "all")
design   <- match.arg(arg_value("--design", "shared"), c("shared", "G_only"))
out_dir  <- arg_value("--out", if (design == "shared") "R/results" else "R/results/size_in_G_only")
tag <- sprintf("iter%d_warmup%d_chains%d_gibbs%d", iter, warmup, chains, gibbs_iter)
cache_dir <- file.path(Sys.getenv("STANIMAL_MS_CACHE",
                                  path.expand("~/.cache/stanimal-manuscript")),
                       paste0("prior_limits_", design))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Cases -----------------------------------------------------------------------

reference <- list(varied = "reference", h2 = 0.35, N = 600L, K = 6L,
                  integration = 0.4, pattern = "independent")
case <- function(varied, ...) utils::modifyList(reference, list(varied = varied, ...))
cases <- c(
  list(reference),
  lapply(c(0.05, 0.1, 0.2, 0.5), function(v) case("h2", h2 = v)),
  lapply(c(150L, 300L, 1200L), function(v) case("N", N = v)),
  lapply(c(2L, 3L, 12L), function(v) case("K", K = v)),
  lapply(c(0, 0.2, 0.6), function(v) case("integration", integration = v)),
  lapply(c(0.1, 0.35), function(v) case("opposed", h2 = v, pattern = "opposed")),
  lapply(c(0.1, 0.35), function(v) case("modules", h2 = v, pattern = "modules")),
  lapply(c(0.05, 0.1), function(v) case("weak", h2 = v, N = 150L)),
  list(case("weak", h2 = 0.05, N = 150L, K = 12L)))
cases <- do.call(rbind, lapply(cases, as.data.frame))
cases$case <- seq_len(nrow(cases))
if (case_ids != "all")
  cases <- cases[cases$case %in% as.integer(strsplit(case_ids, ",")[[1]]), ]

## Simulation ------------------------------------------------------------------

random_correlation <- function(K, integration) {
  if (integration == 0) return(diag(K))
  # with two traits the integration is the squared correlation
  if (K == 2L) return(matrix(c(1, sqrt(integration), sqrt(integration), 1), 2))
  stats::cov2cor(random_covariance(K, method = "factor", integration = integration))
}
# An unstructured residual correlation matrix, with no size axis: an LKJ(2) draw.
residual_correlation <- function(K)
  stats::cov2cor(random_covariance(K, method = "lkj", lkj_prior = 2))
contrast <- function(K, within, between) {
  half <- rep(1:2, length.out = K)
  R <- ifelse(outer(half, half, "=="), within, between)
  diag(R) <- 1
  R
}

simulate_case <- function(cs, rep) {
  set.seed(20261800L + 1000L * cs$case + rep)
  n_gen <- 5L; n_breed <- cs$N %/% n_gen; K <- cs$K
  ped <- data.frame(id = seq_len(cs$N), sire = NA_integer_, dam = NA_integer_)
  sex <- sample(rep(c("M", "F"), length.out = cs$N))
  for (g in 2:n_gen) {
    kids <- ((g - 1) * n_breed + 1):(g * n_breed)
    pool <- seq_len(min(kids) - 1L)
    ped$sire[kids] <- sample(pool[sex[pool] == "M"], n_breed, TRUE)
    ped$dam[kids]  <- sample(pool[sex[pool] == "F"], n_breed, TRUE)
  }
  A <- makeA(ped)
  R_G <- switch(cs$pattern, independent = random_correlation(K, cs$integration),
                opposed = contrast(K, 0.6, 0.6), modules = contrast(K, 0.7, -0.3))
  R_E <- if (cs$pattern == "opposed") contrast(K, 0.6, -0.4) else
    if (design == "G_only") residual_correlation(K) else
      random_correlation(K, if (cs$pattern == "modules") 0.2 else cs$integration)
  # phenotypic variances of 0.5 to 2, heritabilities within 30% of their mean
  v_P <- stats::runif(K, 0.5, 2)
  h2 <- cs$h2 * stats::runif(K, 0.7, 1.3)
  G <- R_G * tcrossprod(sqrt(h2 * v_P))
  E <- R_E * tcrossprod(sqrt((1 - h2) * v_P))
  n <- cs$N
  X <- cbind(Intercept = 1, sex = as.numeric(sex == "M"))
  B <- rbind(rep(10, K), seq(-0.5, 0.5, length.out = K))
  Y <- X %*% B + t(chol(A)) %*% matrix(stats::rnorm(n * K), n) %*% chol(G) +
    matrix(stats::rnorm(n * K), n) %*% chol(E)
  colnames(Y) <- sprintf("t%02d", seq_len(K))
  list(Y = Y, X = X, A = A, G = G, E = E)
}

## Inverse-Wishart fit ----------------------------------------------------------
# Each chain is one call, and the chains differ only in their seed.

iw_priors <- list(iw_half = function(K) list(V = diag(K) / 2, nu = K),
                  iw_small = function(K) list(V = diag(K) * 0.02, nu = K - 1 + 0.002))

# Both kinds of fit return G and E as K x K x iteration x chain arrays.
fit_iw <- function(sim, arm, seed) {
  K <- ncol(sim$Y)
  scale <- apply(stats::lm.fit(sim$X, sim$Y)$residuals, 2, stats::sd)
  Y <- sweep(sim$Y, 2, scale, "/")
  p <- iw_priors[[arm]](K)
  burn <- gibbs_iter %/% 11L
  thin <- max(1L, (gibbs_iter - burn) %/% 1000L)
  runs <- lapply(seq_len(chains), function(ch) {
    set.seed(seed + ch)
    lmm_animal_gibbs(Y, sim$X, sim$A, iter = gibbs_iter, warmup = burn,
                     thin = thin, V = p$V, nu = p$nu)
  })
  # back to the scale of the data
  back <- function(q)
    vapply(runs, function(r) unname(r[[q]]) * c(tcrossprod(scale)), unname(runs[[1]][[q]]))
  list(G = back("G"), E = back("R"), divergences = 0)
}
# Draws of G or E of a fit to the scores, on the traits, transformed chain by chain.
trait_scale <- function(fit, scores, q, names) {
  d <- fit$draws(c("G", "E"))
  per_chain <- lapply(seq_len(posterior::nchains(d)), function(ch) {
    m <- posterior::as_draws_matrix(posterior::subset_draws(d, chain = ch))
    unclass(posterior::as_draws_matrix(to_draws_list(back_transform(m, scores))[[q]]))[, names, drop = FALSE]
  })
  out <- array(NA_real_, c(nrow(per_chain[[1]]), length(per_chain), length(names)),
               list(NULL, NULL, names))
  for (ch in seq_along(per_chain)) out[, ch, ] <- per_chain[[ch]]
  out
}
fit_stan <- function(sim, arm, seed) {
  extra <- switch(arm, default = list(), traits = , ss = list(prior_basis = "traits"),
                  size = list(correlation_prior = "size"))
  scores <- if (arm == "ss") size_shape(sim$Y)
  fit <- suppressWarnings(do.call(lmm_animal, c(
    list(if (is.null(scores)) sim$Y else scores$scores, sim$X, sim$A, iter = iter, warmup = warmup, chains = chains,
         cores = 1, refresh = 0, seed = seed, show_messages = FALSE), extra)))
  K <- ncol(sim$Y)
  get <- function(q) {
    names <- sprintf("%s[%d,%d]", q, rep(seq_len(K), K), rep(seq_len(K), each = K))
    d <- if (is.null(scores)) unclass(fit$draws(q))[, , names, drop = FALSE] else
      trait_scale(fit, scores, q, names)                    # iteration, chain, entry
    array(aperm(d, c(3, 1, 2)), c(K, K, dim(d)[1], dim(d)[2]))
  }
  list(G = get("G"), E = get("E"),
       divergences = sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent))
}

## One fit ---------------------------------------------------------------------

relative_mse <- function(estimate, truth) mean((estimate - truth)^2) / mean(truth^2)
arms <- c("default", "traits", "size", "ss", "iw_half", "iw_small")
if (!is.na(match("--arms", args))) {
  chosen <- strsplit(arg_value("--arms", ""), ",")[[1]]
  stopifnot(length(chosen) > 0, chosen %in% arms)
  arms <- chosen
}
# Heritabilities of size, the mean of the traits, and of shape, the deviations
# from it, from the entries of G and E, one column per draw.
axis_h2 <- function(G, E, K) {
  on <- seq(1, K * K, K + 1)
  shape <- function(S) colSums(S[on, , drop = FALSE]) - colSums(S) / K
  list(size = colSums(G) / colSums(G + E), shape = shape(G) / shape(G + E))
}

run_task <- function(t) {
  cs <- cases[cases$case == t$case, ]
  sim <- simulate_case(cs, t$rep)
  seed <- 20261900L + 100L * t$rep
  elapsed <- system.time(
    f <- (if (startsWith(t$arm, "iw")) fit_iw else fit_stan)(sim, t$arm, seed))[["elapsed"]]
  K <- cs$K; upper <- which(upper.tri(diag(K)))
  lower <- which(lower.tri(diag(K), diag = TRUE))
  d <- dim(f$G); n_draws <- d[3] * d[4]
  G <- matrix(f$G, K * K, n_draws); E <- matrix(f$E, K * K, n_draws)
  diagonal <- seq(1, K * K, K + 1)
  h2 <- G[diagonal, ] / (G[diagonal, ] + E[diagonal, ])
  r_G <- apply(G, 2, function(g) stats::cov2cor(matrix(g, K))[upper])
  r_G <- matrix(r_G, length(upper))
  h2_true <- diag(sim$G) / diag(sim$G + sim$E)
  r_true <- stats::cov2cor(sim$G)[upper]
  covered <- function(x, truth) {
    q <- apply(x, 1, stats::quantile, c(0.025, 0.975))
    mean(q[1, ] <= truth & truth <= q[2, ])
  }
  by_chain <- lapply(lower, function(i) matrix(G[i, ], d[3], d[4]))
  G_hat <- matrix(rowMeans(G), K); r_hat <- rowMeans(r_G)
  axis <- axis_h2(G, E, K)
  axis_true <- axis_h2(matrix(sim$G, K * K), matrix(sim$E, K * K), K)
  gap <- unname(stats::quantile(axis$size - axis$shape, c(0.025, 0.975)))
  # projection of the correlations on the true pattern: 1 is no shrinkage
  slope <- if (all(r_true == 0)) NA_real_ else sum(r_hat * r_true) / sum(r_true^2)
  row <- data.frame(
    cs, rep = t$rep, arm = t$arm, G_mse = relative_mse(G_hat, sim$G),
    E_mse = relative_mse(matrix(rowMeans(E), K), sim$E),
    h2_true = mean(h2_true), h2_est = mean(h2), h2_coverage = covered(h2, h2_true),
    r_slope = slope, r_rmse = sqrt(mean((r_hat - r_true)^2)),
    r_mean_true = mean(r_true), r_mean_est = mean(r_hat),
    r_abs_true = mean(abs(r_true)), r_abs_est = mean(abs(r_G)),
    r_coverage = covered(r_G, r_true),
    max_rhat = max(vapply(by_chain, posterior::rhat, 0)),
    min_ess = min(vapply(by_chain, posterior::ess_bulk, 0)),
    divergences = f$divergences, time_s = elapsed,
    size_h2_true = axis_true$size, size_h2_est = mean(axis$size),
    shape_h2_true = axis_true$shape, shape_h2_est = mean(axis$shape),
    axis_gap_low = gap[1], axis_gap_high = gap[2], row.names = NULL)
  saveRDS(row, task_file(t))
  TRUE
}
task_file <- function(t)
  file.path(cache_dir, sprintf("case%02d_rep%02d_%s_%s.rds", t$case, t$rep, t$arm, tag))

## Run -------------------------------------------------------------------------

tasks <- expand.grid(rep = seq_len(reps), arm = arms, case = cases$case,
                     stringsAsFactors = FALSE)
files <- vapply(seq_len(nrow(tasks)), function(i) task_file(tasks[i, ]), "")
pending <- tasks[!file.exists(files), ]
cat(nrow(tasks), "fits,", nrow(pending), "to run,", parallel, "at a time\n")
if (nrow(pending)) {
  # compile in the parent, so the workers find the programs in the cache
  warm <- simulate_case(cases[1, ], 0L)
  for (extra in list(list(), list(prior_basis = "traits"), list(correlation_prior = "size")))
    invisible(suppressWarnings(do.call(lmm_animal, c(
      list(warm$Y[1:60, 1:2], warm$X[1:60, ], warm$A[1:60, 1:60], iter = 20, warmup = 10,
           chains = 1, refresh = 0, seed = 1, show_messages = FALSE), extra))))
  # largest first: more traits, more individuals, the size prior
  size <- cases$K[match(pending$case, cases$case)]^2 * cases$N[match(pending$case, cases$case)]
  pending <- pending[order(-size, pending$arm != "size"), ]
  status <- parallel::mclapply(seq_len(nrow(pending)), function(i)
    tryCatch(run_task(pending[i, ]), error = function(e)
      sprintf("case %d rep %d %s: %s", pending$case[i], pending$rep[i],
              pending$arm[i], conditionMessage(e))),
    mc.cores = parallel, mc.preschedule = FALSE)
  failed <- Filter(is.character, status)
  if (length(failed)) cat("Failed fits:", unlist(failed), sep = "\n")
}

## Summary ---------------------------------------------------------------------

rows <- do.call(rbind, lapply(files[file.exists(files)], readRDS))
if (nrow(rows) < nrow(tasks)) cat(nrow(tasks) - nrow(rows), "fits are missing\n")
# The fits to the scores have their own file, so that running one set of arms leaves
# the results of the other in place.
axis_columns <- c("size_h2_true", "size_h2_est", "shape_h2_true", "shape_h2_est",
                  "axis_gap_low", "axis_gap_high")
if ("ss" %in% arms)
  write.csv(rows[rows$arm == "ss", ], file.path(out_dir, "prior_limits_scores.csv"), row.names = FALSE)
others <- any(arms != "ss")
if (others)
  write.csv(rows[rows$arm != "ss", setdiff(names(rows), axis_columns)],
            file.path(out_dir, "prior_limits.csv"), row.names = FALSE)
keys <- c("case", "varied", "h2", "N", "K", "integration", "pattern", "arm")
measures <- c("G_mse", "h2_true", "h2_est", "h2_coverage", "r_slope", "r_rmse",
              "r_mean_true", "r_mean_est", "r_coverage", "min_ess", "time_s")
summary_table <- do.call(rbind, lapply(split(rows, rows[c("arm", "case")], drop = TRUE), function(d)
  data.frame(d[1, keys], reps = nrow(d),
             lapply(d[measures], function(x) if (all(is.na(x))) NA else stats::median(x, na.rm = TRUE)),
             h2_coverage_mean = mean(d$h2_coverage), r_coverage_mean = mean(d$r_coverage),
             not_converged = sum(d$max_rhat > 1.05), divergences = sum(d$divergences),
             row.names = NULL)))
if (others)
  write.csv(summary_table[summary_table$arm != "ss", ], file.path(out_dir, "prior_limits_summary.csv"),
            row.names = FALSE)
write.csv(data.frame(design = design, stanimal = as.character(utils::packageVersion("stanimal")),
                     cmdstan = cmdstanr::cmdstan_version(), R = as.character(getRversion()),
                     reps = reps, iter = iter, warmup = warmup, chains = chains,
                     gibbs_iter = gibbs_iter),
          file.path(out_dir, "prior_limits_meta.csv"), row.names = FALSE)
options(width = 160)
print(format(summary_table[c("varied", "h2", "N", "K", "integration", "arm", "G_mse", "h2_true",
                             "h2_est", "r_slope", "h2_coverage_mean", "r_coverage_mean",
                             "not_converged", "divergences", "time_s")], digits = 2), row.names = FALSE)

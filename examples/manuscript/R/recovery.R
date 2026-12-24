# Recovery: a factor-structured G with correlated residuals
#
# Simulates one data set under Scenario A of R/recovery_replicates.R (12 traits, a
# three-factor genetic covariance with overlapping factors, and a correlated
# residual covariance), fits the five multivariate structures of lmm_animal()
# and compares them three ways:
#
#   1. recovery: relative MSE of G, E, h2 and corrG against the simulated truth
#   2. held-out predictive density: loo_compare() on the pointwise log_lik
#   3. cost: minimum bulk ESS of G and wall time per fit
#
# The true model is "G factor, E unstructured", so this is the recovery check
# for the factor structure under realistic (correlated) residuals. The three
# Stan programs are compiled into the shared cache first, so the timings in the
# table measure sampling and not one-time compilation.
#
# Run from the manuscript root:
#   Rscript R/recovery.R
# For a quick smoke test, shrink the sampler:
#   Rscript R/recovery.R --iter 200 --warmup 100 --chains 2 --cores 2
#
# Figures are written to R/figures/, tables to R/results/.

if (!requireNamespace("cmdstanr", quietly = TRUE))
  stop("Install cmdstanr and CmdStan first: https://mc-stan.org/cmdstanr/")
if (!requireNamespace("loo", quietly = TRUE))
  stop("Install the loo package first: install.packages(\"loo\").")
if (!requireNamespace("patchwork", quietly = TRUE))
  stop("Install the patchwork package first: install.packages(\"patchwork\").")
if (!requireNamespace("svglite", quietly = TRUE))
  stop("Install the svglite package first: install.packages(\"svglite\").")

library(stanimal)

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(as.integer(default))
  as.integer(args[i + 1L])
}
iter   <- arg_value("--iter", 2000L)
warmup <- arg_value("--warmup", 1000L)
chains <- arg_value("--chains", 4L)
cores  <- arg_value("--cores", 4L)
force  <- "--force" %in% args

figure_dir <- file.path("R", "figures")
results_dir <- file.path("R", "results")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
cache_dir <- Sys.getenv("STANIMAL_MS_CACHE", path.expand("~/.cache/stanimal-manuscript"))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

## Simulation ----------------------------------------------------------------
# One data set of Scenario A, which is not one of the 20 replicates of
# R/recovery_replicates.R: that script draws its data under the L'Ecuyer
# generator and this one under R's default, so the same seed gives other data. A fixed
# three-factor G with overlapping factors (see R/recovery_simulation.R), an
# LKJ(2) residual covariance, a five-generation pedigree of 600 and fixed
# effects for sex and age. So this is one more draw from that scenario, fitted with
# every residual structure as well.

source("R/recovery_simulation.R")
scenario <- "A"
replicate <- 1L
sim <- simulate_replicate(scenario, replicate)
n_factors <- 3L
G <- sim$G
E <- sim$E
A <- sim$A
X <- sim$X
Y <- sim$Y
n <- nrow(A)
# one decomposition of A for the five fits and their LOO
eig <- eigen(A, symmetric = TRUE)
eigen_A <- list(Q = eig$vectors, lambda = eig$values)

# The five fits are expensive, so they are cached and reused across runs. The
# cache is keyed by everything that changes the posterior: the scenario and replicate
# (which fix the simulation), the trait count and the sampler settings. Pass
# --force to refit from scratch.
cache_file <- file.path(
  cache_dir,
  sprintf("recovery_fits_scenario%s_rep%02d_k%d_iter%d_warmup%d_chains%d.rds",
          scenario, replicate, n_traits, iter, warmup, chains))
use_cache <- file.exists(cache_file) && !force

if (!use_cache) {

## Warm the compilation cache ------------------------------------------------

model_code <- function(file) {
  paste(readLines(system.file("stan", file, package = "stanimal"),
                  warn = FALSE), collapse = "\n")
}

cat("Compiling the four Stan programs once, so the timings below measure\n")
cat("sampling and not one-time compilation:\n")
# animalModelGH2Basis.stan is the default unstructured model (prior_basis =
# "phenotypic"), animalModelGH2.stan the one with the priors on the traits.
for (file in c("animalModelGH2Basis.stan", "animalModelGH2.stan",
               "animalModelGFactor.stan", "animalModelGSharedFactor.stan")) {
  stan_file <- cmdstanr::write_stan_file(model_code(file),
                                         dir = stanimal::stan_cache_dir())
  t <- system.time(cmdstanr::cmdstan_model(stan_file))[["elapsed"]]
  cat(sprintf("  %-30s %.1f s\n", file, t))
}

}

## Comparison helpers --------------------------------------------------------

corr_of <- function(S) {
  if (nrow(S) < 2L) return(numeric(0))
  cov2cor(S)[upper.tri(S)]
}

relative_mse <- function(estimate, truth)
  mean((estimate - truth)^2) / mean(truth^2)

# The minimum bulk ESS over the unique entries of G. The chain structure has to
# be kept: `ess_bulk` on one concatenated vector is a single-chain estimate and
# treats the join between two chains as one long correlation, which understates
# the ESS by a factor of two or more when the chains disagree -- which is the
# case that matters, since a fit whose chains disagree is the one being
# diagnosed.
ess_min <- function(fit, n_traits) {
  pairs <- which(lower.tri(diag(n_traits), diag = TRUE), arr.ind = TRUE)
  keep <- sprintf("G[%d,%d]", pairs[, 1], pairs[, 2])
  d <- fit$draws(variables = "G")[, , keep]
  s <- posterior::summarize_draws(d, ess_bulk = posterior::ess_bulk)
  min(s$ess_bulk, na.rm = TRUE)
}

fit_model <- function(label, ...) {
  elapsed <- system.time(
    fit <- lmm_animal(Y, X, A, iter = iter, warmup = warmup,
                      chains = chains, cores = cores, refresh = 0,
                      eigen_A = eigen_A, ...)
  )[["elapsed"]]

  g_draws <- fit_draws(fit)$G
  pairs <- which(lower.tri(diag(n_traits), diag = TRUE), arr.ind = TRUE)
  min_ess <- ess_min(fit, n_traits)

  diagnostics <- fit$diagnostic_summary(quiet = TRUE)
  # leave-one-individual-out (the fit_loo() default after stanimal 0.8.1)
  loo_fit <- withCallingHandlers(
    fit_loo(fit, eigen_A = eigen_A),
    warning = function(w) {
      if (grepl("Pareto k diagnostic", conditionMessage(w)))
        invokeRestart("muffleWarning")
    })
  estimates <- loo_fit$estimates

  list(
    row = data.frame(
      model = label,
      G_relative_mse = relative_mse(draws_mean(fit, "G"), G),
      E_relative_mse = relative_mse(draws_mean(fit, "E"), E),
      h2_relative_mse = relative_mse(draws_mean(fit, "h2"),
                                     diag(G) / diag(G + E)),
      corrG_relative_mse = relative_mse(corr_of(draws_mean(fit, "G")),
                                        corr_of(G)),
      elpd = unname(estimates["elpd_loo", "Estimate"]),
      se_elpd = unname(estimates["elpd_loo", "SE"]),
      p_loo = unname(estimates["p_loo", "Estimate"]),
      pareto_k_high = sum(loo_fit$diagnostics$pareto_k > 0.7),
      pareto_k_max = max(loo_fit$diagnostics$pareto_k),
      min_ess = min_ess,
      max_rhat = max(posterior::summarize_draws(
        fit$draws(variables = c("G", "E")), "rhat")$rhat, na.rm = TRUE),
      ess_ratio = min_ess / posterior::ndraws(fit$draws(variables = "G")),
      divergences = sum(diagnostics$num_divergent),
      time_s = elapsed
    ),
    # The fit handle dies with its temporary CSVs, so the cache stores the
    # extracted draws and the LOO object, which are self-contained.
    draws = posterior::as_draws_array(fit$draws(
      variables = c("G", "E", "h2", "corrG"))),
    loo = loo_fit,
    diagnostics = diagnostics)
}

## The five models -----------------------------------------------------------

if (use_cache) {
  cat("Loading cached fits from", cache_file, "\n")
  fits <- readRDS(cache_file)
} else {
fits <- list()

fits[["G us, E us"]] <- fit_model(
  "G us, E us",
  residual_structure = "unstructured",
  genetic_structure = "unstructured"
)

fits[["G us, E diag"]] <- fit_model(
  "G us, E diag",
  residual_structure = "diagonal",
  genetic_structure = "unstructured"
)

fits[["G factor, E us"]] <- fit_model(
  "G factor, E us",
  residual_structure = "unstructured",
  genetic_structure = "factor", n_factors = n_factors
)

fits[["G factor, E diag"]] <- fit_model(
  "G factor, E diag",
  residual_structure = "diagonal",
  genetic_structure = "factor", n_factors = n_factors
)

fits[["G factor, E shared"]] <- fit_model(
  "G factor, E shared",
  residual_structure = "shared_factor",
  genetic_structure = "factor", n_factors = n_factors
)

saveRDS(fits, cache_file)
cat("Cached the five fits to", cache_file, "\n")
}

## Recovery table ------------------------------------------------------------

truth_row <- data.frame(
  model = "truth", G_relative_mse = 0, E_relative_mse = 0,
  h2_relative_mse = 0, corrG_relative_mse = 0,
  elpd = NA_real_, se_elpd = NA_real_, p_loo = NA_real_,
  pareto_k_high = NA_integer_, pareto_k_max = NA_real_, min_ess = NA_real_,
  max_rhat = NA_real_,
  ess_ratio = NA_real_, divergences = NA_integer_, time_s = NA_real_)

results <- rbind(truth_row, do.call(rbind, lapply(fits, `[[`, "row")))

print_table <- results
print_table$time_s <- round(print_table$time_s, 1)
for (j in c("G_relative_mse", "E_relative_mse", "h2_relative_mse",
            "corrG_relative_mse"))
  print_table[[j]] <- round(sqrt(print_table[[j]]), 4)
print_table$elpd <- round(print_table$elpd, 1)
print_table$se_elpd <- round(print_table$se_elpd, 1)
print_table$p_loo <- round(print_table$p_loo, 1)
print_table$min_ess <- round(print_table$min_ess, 0)
print_table$ess_ratio <- round(print_table$ess_ratio, 3)

cat("\n", n_traits, " traits, ", n, " individuals, ", n_factors,
    " true genetic factors\n", sep = "")
cat("Relative RMSE (sqrt of relative MSE) of each structure against the\n")
cat("simulated truth; min_ess over the unique elements of G; ess_ratio over\n")
cat("the retained draws; time is sampling only.\n\n")
print(print_table, row.names = FALSE)

write.csv(results, file.path(results_dir, "recovery_comparison.csv"),
          row.names = FALSE)

## Resolved genetic correlations ---------------------------------------------
# Pairs whose 95% interval excludes zero, split by whether the simulated
# correlation is zero (traits that share no factor) or not.

true_r <- stats::cov2cor(G)[upper.tri(G)]
true_zero <- abs(true_r) < 1e-12
resolved <- do.call(rbind, lapply(names(fits), function(m) {
  d <- posterior::as_draws_matrix(fits[[m]]$draws)
  idx <- which(upper.tri(G), arr.ind = TRUE)
  r <- d[, sprintf("corrG[%d,%d]", idx[, 1], idx[, 2]), drop = FALSE]
  lo <- apply(r, 2, stats::quantile, 0.025)
  hi <- apply(r, 2, stats::quantile, 0.975)
  ex <- lo > 0 | hi < 0
  covered <- lo <= true_r & true_r <= hi
  data.frame(model = m,
             nonzero_pairs = sum(!true_zero), nonzero_resolved = sum(ex & !true_zero),
             zero_pairs = sum(true_zero), zero_resolved = sum(ex & true_zero),
             coverage = mean(covered))
}))
cat("\nGenetic correlations whose 95% interval excludes zero:\n")
print(resolved, row.names = FALSE, digits = 3)
write.csv(resolved, file.path(results_dir, "recovery_resolved.csv"),
          row.names = FALSE)

## Held-out predictive comparison -------------------------------------------

comparison <- as.data.frame(loo::loo_compare(lapply(fits, `[[`, "loo")))
if (!"model" %in% names(comparison)) {
  comparison$model <- rownames(comparison)
  rownames(comparison) <- NULL
}
comparison <- comparison[, intersect(c("model", "elpd_diff", "se_diff",
                                       "elpd_loo", "p_loo"),
                                     names(comparison)), drop = FALSE]
numeric_columns <- vapply(comparison, is.numeric, logical(1))
comparison[numeric_columns] <- lapply(comparison[numeric_columns], round, 1)

cat("\nHeld-out predictive density, best first (higher ELPD is better):\n")
print(comparison, row.names = FALSE)

write.csv(comparison, file.path(results_dir, "recovery_loo.csv"),
          row.names = FALSE)

## Metadata for reproducibility ----------------------------------------------

meta <- data.frame(
  stanimal = as.character(packageVersion("stanimal")),
  cmdstan = cmdstanr::cmdstan_version(),
  scenario = scenario, replicate = replicate, seed = sim$seed,
  n_individuals = n, n_traits = n_traits, n_factors = n_factors,
  iter = iter, warmup = warmup, chains = chains, cores = cores)
write.csv(meta, file.path(results_dir, "recovery_meta.csv"), row.names = FALSE)

## Figures -------------------------------------------------------------------

# The figures are exported at the document's \textwidth (406.59 pt), so their
# SVG form is the size they will be printed at. PDFs are also written for
# pdflatex, which does not read SVG.
doc_width_in <- 406.58981 / 72.27

# The five structures in the order the table reports them, so the figure and
# the table read together. The generating structure is shaded.
structure_order <- c("G factor, E us", "G us, E us", "G us, E diag",
                     "G factor, E shared", "G factor, E diag")
structure_labels <- c("G factor, E us" = "factor G, unstructured E",
                      "G us, E us" = "unstructured G, unstructured E",
                      "G us, E diag" = "unstructured G, diagonal E",
                      "G factor, E shared" = "factor G, shared-factor E",
                      "G factor, E diag" = "factor G, diagonal E")

fitted_rows <- results[results$model != "truth", ]
fitted_rows$model <- factor(fitted_rows$model, levels = structure_order)

rmse <- data.frame(
  model = rep(fitted_rows$model, 4),
  quantity = factor(rep(c("G", "E", "h^2", "corr~G"), each = nrow(fitted_rows)),
                    levels = c("G", "E", "h^2", "corr~G")),
  rmse = sqrt(c(fitted_rows$G_relative_mse, fitted_rows$E_relative_mse,
                fitted_rows$h2_relative_mse, fitted_rows$corrG_relative_mse)))
rmse$generating <- rmse$model == "G factor, E us"
rmse$model_label <- factor(structure_labels[as.character(rmse$model)],
                           levels = unname(structure_labels[structure_order]))

accent <- "#2166AC"
grey <- "#B3B3B3"

# One panel per quantity, free axis so the small errors are not flattened by
# the large ones. The generating structure is the shaded bar in every panel.
p_rmse <- ggplot2::ggplot(rmse, ggplot2::aes(x = rmse, y = model_label,
                                             fill = generating)) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::scale_y_discrete(limits = rev(levels(rmse$model_label))) +
  ggplot2::facet_wrap(~ quantity, ncol = 1, scales = "free_x",
                      labeller = ggplot2::label_parsed,
                      strip.position = "top") +
  ggplot2::scale_fill_manual(values = c("TRUE" = accent, "FALSE" = grey),
                             guide = "none") +
  ggplot2::labs(x = "Relative RMSE (lower is better)", y = NULL) +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    panel.spacing.y = ggplot2::unit(1.4, "lines"),
    strip.text = ggplot2::element_text(size = 10),
    axis.text.y = ggplot2::element_text(size = 8))
ggplot2::ggsave(file.path(figure_dir, "recovery_rmse.pdf"), p_rmse,
                width = 6.5, height = 5.5)
ggplot2::ggsave(file.path(figure_dir, "recovery_rmse.svg"), p_rmse,
                width = doc_width_in, height = doc_width_in * 5.5 / 6.5,
                device = svglite::svglite)

# The recovered genetic correlations, drawn with the package's plot_corr():
# one row per scenario, each with the simulated matrix, a factor fit and the
# unstructured fit, sharing one color bar on the same fixed [-1, 1] scale.
# Row A is this data set (factor M = 3 is the generating model). Row B is
# one data set of Scenario B, also not one of the 20 replicates, whose G has no factor
# structure; it is fitted here with the generating unstructured G and with
# M = 5, the better of the two factor models there. Those two fits are cached
# separately, as posterior mean correlation matrices.

example_B_file <- file.path(
  cache_dir,
  sprintf("recovery_example_scenarioB_rep%02d_k%d_iter%d_warmup%d_chains%d.rds",
          replicate, n_traits, iter, warmup, chains))
if (file.exists(example_B_file) && !force) {
  example_B <- readRDS(example_B_file)
} else {
  sim_B <- simulate_replicate("B", replicate)
  eig_B <- eigen(sim_B$A, symmetric = TRUE)
  fit_B <- function(...) {
    fit <- lmm_animal(sim_B$Y, sim_B$X, sim_B$A, iter = iter, warmup = warmup,
                      chains = chains, cores = cores, refresh = 0,
                      seed = sim_B$seed, residual_structure = "unstructured",
                      eigen_A = list(Q = eig_B$vectors, lambda = eig_B$values),
                      show_messages = FALSE, ...)
    d <- fit$diagnostic_summary(quiet = TRUE)
    list(corrG = draws_mean(fit, "corrG", traits = traits),
         max_rhat = max(posterior::summarize_draws(
           fit$draws(variables = c("G", "E")), "rhat")$rhat, na.rm = TRUE),
         divergences = sum(d$num_divergent))
  }
  example_B <- list(
    G = sim_B$G,
    unstructured = fit_B(genetic_structure = "unstructured"),
    factor = fit_B(genetic_structure = "factor", n_factors = 5L))
  saveRDS(example_B, example_B_file)
}
cat(sprintf("\nScenario B example: max Rhat %.3f (unstructured), %.3f (M = 5); divergences %d, %d\n",
            example_B$unstructured$max_rhat, example_B$factor$max_rhat,
            example_B$unstructured$divergences, example_B$factor$divergences))

corr_panels <- list(
  plot_corr(cov2cor(G), "A: simulated"),
  plot_corr(draws_mean(fits[["G factor, E us"]]$draws, "corrG",
                       traits = traits), "A: factor G, M = 3"),
  plot_corr(draws_mean(fits[["G us, E us"]]$draws, "corrG", traits = traits),
            "A: unstructured G"),
  plot_corr(cov2cor(example_B$G), "B: simulated"),
  plot_corr(example_B$factor$corrG, "B: factor G, M = 5"),
  plot_corr(example_B$unstructured$corrG, "B: unstructured G"))
p_corr <- patchwork::wrap_plots(corr_panels, nrow = 2) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom",
                 axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
ggplot2::ggsave(file.path(figure_dir, "recovery_corrG.pdf"), p_corr,
                width = 12, height = 8)
ggplot2::ggsave(file.path(figure_dir, "recovery_corrG.svg"), p_corr,
                width = doc_width_in, height = doc_width_in * 8 / 12,
                device = svglite::svglite)

## Convergence check on the true-structure fit -------------------------------

cat("\nDiagnostics of the true-structure fit (G factor, E us):\n")
print(fits[["G factor, E us"]]$diagnostics)

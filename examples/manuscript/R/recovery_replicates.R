# Recovery replicates: two scenarios, twenty replicates each
#
# The single-seed study in R/recovery.R fits five structures to one data set of
# Scenario A, simulated under another random number generator and so not one of
# the replicates here. This script asks how the structures do across replicates and
# under truths that are less convenient for the factor model.
#
#   Scenario A, factor G, less favourable. A fixed three-factor G with
#   overlapping modules (8 of 12 traits load on two factors), two factors of
#   nearly equal size and a weaker third (column sums of squares 2.24, 2.03 and
#   1.18), mixed signs (13 negative genetic correlations, from -0.43 to 0.65)
#   and uneven uniquenesses (communality 0.21 to 0.74). E is drawn anew per
#   replicate from LKJ(2). Fits: unstructured G, and factor G with M = 2, 3, 5.
#
#   Scenario B, unstructured G. G is drawn anew per replicate with
#   random_covariance(method = "partial"), the construction of
#   evolqg::RandomMatrix(), rejected until its correlation matrix has a
#   condition number below 1e4 (about 1 draw in 330 at 12 traits, R/partial_condition.R; the accepted
#   draws keep most of the method's integration). Genetic variances are uniform
#   on (0.25, 0.6) and residual variances on (0.6, 1.0), so h2 runs roughly
#   from 0.2 to 0.5. E is LKJ(2). Fits: unstructured G (the truth), and factor
#   G with M = 3 and 5.
#
# Every fit has an unstructured E. Each replicate draws its own pedigree (five
# generations of 120, as in R/recovery.R), fixed-effect design, E (and G in B)
# and data from its own seed. Per fit: relative MSE of G, E, h2 and corrG
# against that replicate's truth, leave-one-individual-out LOO, minimum bulk
# ESS of G, largest Rhat over G and E, divergences, wall time, and for factor
# fits the sign-aligned mean loadings (cached, not summarised: loadings are
# identified only up to a rotation, so counts of columns used or duplicated
# from posterior-mean loadings measure the rotation, not the fit).
#
# The fits run in parallel, one forked worker per fit, each running its chains
# in parallel; --parallel sets the number of workers, so the cores used are
# parallel x chains. Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# MKL_NUM_THREADS=1.
#
# Run from the manuscript root:
#   Rscript R/recovery_replicates.R --reps 20 --parallel 14
# Smoke test:
#   Rscript R/recovery_replicates.R --reps 1 --parallel 2 --iter 100 \
#     --warmup 50 --chains 2
# Each fit is cached in $STANIMAL_MS_CACHE/recovery_replicates/ and skipped on a
# re-run unless --force is passed. Writes R/results/recovery_replicates.csv
# (one row per fit), R/results/recovery_replicates_summary.csv and
# R/figures/recovery_replicates.{pdf,svg}.

suppressMessages(library(stanimal))

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(as.integer(default))
  as.integer(args[i + 1L])
}
n_reps   <- arg_value("--reps", 20L)
parallel <- arg_value("--parallel", 14L)
iter     <- arg_value("--iter", 2000L)
warmup   <- arg_value("--warmup", 1000L)
chains   <- arg_value("--chains", 4L)
force    <- "--force" %in% args

cache_dir <- file.path(Sys.getenv("STANIMAL_MS_CACHE",
                                  path.expand("~/.cache/stanimal-manuscript")),
                       "recovery_replicates")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("R/results", showWarnings = FALSE)
dir.create("R/figures", showWarnings = FALSE)

source("R/recovery_simulation.R")

## Fits ------------------------------------------------------------------------

models <- list(
  A = list("G us" = list(genetic_structure = "unstructured"),
           "G factor M2" = list(genetic_structure = "factor", n_factors = 2L),
           "G factor M3" = list(genetic_structure = "factor", n_factors = 3L),
           "G factor M5" = list(genetic_structure = "factor", n_factors = 5L)),
  B = list("G us" = list(genetic_structure = "unstructured"),
           "G factor M3" = list(genetic_structure = "factor", n_factors = 3L),
           "G factor M5" = list(genetic_structure = "factor", n_factors = 5L)))
true_model <- c(A = "G factor M3", B = "G us")

tasks <- do.call(rbind, lapply(names(models), function(sc)
  expand.grid(scenario = sc, rep = seq_len(n_reps), model = names(models[[sc]]),
              stringsAsFactors = FALSE)))
task_file <- function(t)
  file.path(cache_dir, sprintf("%s_rep%02d_%s.rds", t$scenario, t$rep,
                               gsub(" ", "_", t$model)))

relative_mse <- function(estimate, truth)
  mean((estimate - truth)^2) / mean(truth^2)
corr_of <- function(S) stats::cov2cor(S)[upper.tri(S)]

run_task <- function(t) {
  sim <- simulate_replicate(t$scenario, t$rep)
  eig <- eigen(sim$A, symmetric = TRUE)
  eigen_A <- list(Q = eig$vectors, lambda = eig$values)
  spec <- models[[t$scenario]][[t$model]]
  elapsed <- system.time(
    fit <- suppressWarnings(do.call(lmm_animal, c(
      list(sim$Y, sim$X, sim$A, iter = iter, warmup = warmup, chains = chains,
           cores = chains, refresh = 0, seed = sim$seed,
           residual_structure = "unstructured", eigen_A = eigen_A,
           show_messages = FALSE),
      spec))))[["elapsed"]]
  loo_fit <- suppressWarnings(fit_loo(fit, eigen_A = eigen_A))
  G_hat <- draws_mean(fit, "G")
  E_hat <- draws_mean(fit, "E")
  diagnostics <- fit$diagnostic_summary(quiet = TRUE)
  pairs <- which(lower.tri(diag(n_traits), diag = TRUE), arr.ind = TRUE)
  g_vars <- sprintf("G[%d,%d]", pairs[, 1], pairs[, 2])
  ess <- posterior::summarize_draws(fit$draws(variables = "G")[, , g_vars],
                                    ess_bulk = posterior::ess_bulk)$ess_bulk
  rhat <- posterior::summarize_draws(fit$draws(variables = c("G", "E")),
                                     "rhat")$rhat
  factor_fit <- identical(spec$genetic_structure, "factor")
  out <- list(
    row = data.frame(
      scenario = t$scenario, rep = t$rep, model = t$model,
      G_relative_mse = relative_mse(G_hat, sim$G),
      E_relative_mse = relative_mse(E_hat, sim$E),
      h2_relative_mse = relative_mse(diag(G_hat) / diag(G_hat + E_hat),
                                     diag(sim$G) / diag(sim$G + sim$E)),
      corrG_relative_mse = relative_mse(corr_of(G_hat), corr_of(sim$G)),
      elpd = loo_fit$estimates["elpd_loo", "Estimate"],
      se_elpd = loo_fit$estimates["elpd_loo", "SE"],
      p_loo = loo_fit$estimates["p_loo", "Estimate"],
      pareto_k_high = sum(loo_fit$diagnostics$pareto_k > 0.7),
      pareto_k_max = max(loo_fit$diagnostics$pareto_k),
      min_ess = min(ess, na.rm = TRUE),
      max_rhat = max(rhat, na.rm = TRUE),
      divergences = sum(diagnostics$num_divergent),
      ebfmi_min = min(diagnostics$ebfmi),
      time_s = elapsed,
      G_condition = if (t$scenario == "B")
        attr(sim$G, "condition") else NA_real_),
    pointwise_elpd = loo_fit$pointwise[, "elpd_loo"],
    loadings = if (factor_fit) unclass(draws_mean(fit, "loadings")) else NULL,
    communality = if (factor_fit) draws_mean(fit, "communality") else NULL)
  saveRDS(out, task_file(t))
  invisible(TRUE)
}

pending <- tasks[force | !file.exists(vapply(seq_len(nrow(tasks)), function(i)
  task_file(tasks[i, ]), character(1))), ]
cat(nrow(tasks), "fits,", nrow(pending), "to run,", parallel, "at a time,",
    chains, "chains each\n")

if (nrow(pending)) {
  # Compile both Stan programs in the parent, so the forked workers find them
  # in the cache instead of compiling the same file at once.
  warm <- simulate_replicate("A", 1L)
  for (spec in list(list(genetic_structure = "unstructured"),
                    list(genetic_structure = "factor", n_factors = 2L)))
    invisible(suppressWarnings(do.call(lmm_animal, c(
      list(warm$Y[1:60, ], warm$X[1:60, ], warm$A[1:60, 1:60], iter = 20,
           warmup = 10, chains = 1, refresh = 0, seed = 1,
           show_messages = FALSE), spec))))
  RNGkind("L'Ecuyer-CMRG")
  status <- parallel::mclapply(seq_len(nrow(pending)), function(i) {
    t <- pending[i, ]
    tryCatch(run_task(t), error = function(e)
      sprintf("%s rep %d %s: %s", t$scenario, t$rep, t$model,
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
cached <- lapply(seq_len(nrow(tasks)), function(i) readRDS(task_file(tasks[i, ])))

rows <- do.call(rbind, lapply(cached, `[[`, "row"))

# Within each replicate, every model against the true one: the difference in
# ELPD and its standard error from the pointwise terms, and the rank.
rows$elpd_diff_vs_true <- NA_real_
rows$se_diff_vs_true <- NA_real_
rows$elpd_rank <- NA_integer_
for (sc in unique(rows$scenario)) for (r in unique(rows$rep)) {
  idx <- which(rows$scenario == sc & rows$rep == r)
  pw <- lapply(idx, function(i) cached[[i]]$pointwise_elpd)
  ref <- pw[[match(true_model[[sc]], rows$model[idx])]]
  rows$elpd_diff_vs_true[idx] <- vapply(pw, function(p) sum(p - ref), 0)
  rows$se_diff_vs_true[idx] <- vapply(pw, function(p)
    sqrt(length(p)) * stats::sd(p - ref), 0)
  rows$elpd_rank[idx] <- rank(-rows$elpd[idx], ties.method = "min")
}
write.csv(rows, "R/results/recovery_replicates.csv", row.names = FALSE)

summarise_group <- function(d) {
  q <- function(x) stats::quantile(x, c(0.5, 0, 1), names = FALSE, na.rm = TRUE)
  out <- data.frame(scenario = d$scenario[1], model = d$model[1],
                    reps = nrow(d))
  for (v in c("G_relative_mse", "E_relative_mse", "h2_relative_mse",
              "corrG_relative_mse", "elpd_diff_vs_true", "min_ess",
              "time_s")) {
    s <- q(d[[v]])
    out[[paste0(v, "_median")]] <- s[1]
    out[[paste0(v, "_min")]] <- s[2]
    out[[paste0(v, "_max")]] <- s[3]
  }
  out$ranked_first <- mean(d$elpd_rank == 1L)
  out$beats_true_by_2se <- mean(d$elpd_diff_vs_true > 2 * d$se_diff_vs_true)
  out$loses_to_true_by_2se <- mean(-d$elpd_diff_vs_true >
                                     2 * d$se_diff_vs_true)
  out$max_rhat <- max(d$max_rhat)
  out$divergences <- sum(d$divergences)
  out$pareto_k_high_median <- stats::median(d$pareto_k_high)
  out
}
groups <- split(rows, list(rows$scenario, rows$model), drop = TRUE)
summary_table <- do.call(rbind, lapply(groups, summarise_group))
rownames(summary_table) <- NULL
summary_table <- summary_table[order(summary_table$scenario,
                                     summary_table$model), ]
write.csv(summary_table, "R/results/recovery_replicates_summary.csv",
          row.names = FALSE)
print(summary_table[, c("scenario", "model", "G_relative_mse_median",
                        "corrG_relative_mse_median", "h2_relative_mse_median",
                        "ranked_first", "loses_to_true_by_2se",
                        "max_rhat", "divergences")],
      row.names = FALSE, digits = 3)

## Figure ----------------------------------------------------------------------

long <- do.call(rbind, lapply(c("G", "E", "h2", "corrG"), function(q)
  data.frame(scenario = paste("Scenario", rows$scenario), model = rows$model,
             quantity = q,
             rmse = sqrt(rows[[paste0(q, "_relative_mse")]]))))
long$quantity <- factor(long$quantity, levels = c("G", "E", "h2", "corrG"),
                        labels = c("G", "E", "h^2", "corr~G"))
long$true <- (long$scenario == "Scenario A" & long$model == true_model[["A"]]) |
  (long$scenario == "Scenario B" & long$model == true_model[["B"]])
p <- ggplot2::ggplot(long, ggplot2::aes(x = rmse, y = model, colour = true)) +
  ggplot2::geom_point(alpha = 0.5,
                      position = ggplot2::position_jitter(height = 0.15,
                                                          width = 0, seed = 1)) +
  ggplot2::stat_summary(fun = stats::median, geom = "point", shape = 124,
                        size = 6, colour = "black") +
  ggplot2::facet_grid(scenario ~ quantity, scales = "free",
                      labeller = ggplot2::labeller(quantity =
                                                     ggplot2::label_parsed)) +
  ggplot2::scale_colour_manual(values = c("TRUE" = "#2166AC",
                                          "FALSE" = "#8C8C8C"),
                               guide = "none") +
  ggplot2::labs(x = "Relative RMSE (lower is better)", y = NULL) +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
ggplot2::ggsave("R/figures/recovery_replicates.pdf", p, width = 9, height = 4.5)
ggplot2::ggsave("R/figures/recovery_replicates.svg", p, width = 9,
                height = 4.5)

meta <- data.frame(
  stanimal = as.character(packageVersion("stanimal")),
  cmdstan = cmdstanr::cmdstan_version(), reps = n_reps, iter = iter,
  warmup = warmup, chains = chains, n_individuals = 600L,
  n_traits = n_traits, seeds = "A: 20261200 + rep; B: 20261300 + rep",
  host = Sys.info()[["nodename"]])
write.csv(meta, "R/results/recovery_replicates_meta.csv", row.names = FALSE)
cat("\nWrote R/results/recovery_replicates{,_summary,_meta}.csv and",
    "R/figures/recovery_replicates.{pdf,svg}\n")

# The LKJ prior on the traits and the size prior, replicated across scenarios.
#
# These are the two priors the default is compared with in the Supporting
# Information (Table tab:prior_basis). The default itself is fitted to the same
# data by R/pooled_basis_replicates.R.
#
# Scenarios (12 traits, five-generation pedigree, 600 individuals unless noted):
#   int60, int20   size-dominated G (R/size_shape_mixing.R)
#   A              three overlapping factors with mixed signs (recovery_simulation.R)
#   B              unstructured G drawn per replicate
#   Alow           Scenario A with G multiplied by 0.15 (heritabilities near 0.1)
#   int60_n150, B_n150   the last 150 individuals of int60 and of B
# Arms:
#   trait_h2              prior_basis = "traits"
#   size                  correlation_prior = "size"
#   uni_h2                univariate fit of the first trait
#   *_miss                10% of records masked at random (int60 and A only)
#
# Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1:
#   Rscript R/prior_basis_replicates.R --reps 10 --parallel 32
# Needs stanimal 0.10.0.
#
# The stored results also have arms that no released version can fit, from the
# development build used to choose the default: half-normal genetic and residual
# scales (trait_var, phen_var, uni_var) and the phenotypic basis with
# independent beta priors on the axis heritabilities, before they were pooled
# (phen_h2). The paper uses none of them, and a complete rerun drops them.
# Writes prior_basis_replicates{,_summary}.csv. Only the int60 and int20 scenarios depend on the design.
# --design shared (default) gives E a size axis at the integration of G, and
# --design G_only draws E from an LKJ(2) distribution, with no size axis. The first
# writes to R/results/ and the second to R/results/size_in_G_only/, unless --out
# names another folder, and each has its own cache.

suppressMessages(library(stanimal))
stopifnot(utils::packageVersion("stanimal") >= "0.10.0")

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1L]
}
parallel <- as.integer(arg_value("--parallel", 4L))
reps     <- as.integer(arg_value("--reps", 10L))
iter     <- as.integer(arg_value("--iter", 2000L))
warmup   <- as.integer(arg_value("--warmup", 1000L))
chains   <- 4L
design   <- match.arg(arg_value("--design", "shared"), c("shared", "G_only"))
out_dir  <- arg_value("--out", if (design == "shared") "R/results" else "R/results/size_in_G_only")
tag <- sprintf("iter%d_warmup%d", iter, warmup)
`%||%` <- function(a, b) if (is.null(a)) b else a

cache_dir <- file.path(Sys.getenv("STANIMAL_MS_CACHE",
                                  path.expand("~/.cache/stanimal-manuscript")),
                       paste0("prior_basis_replicates_", design))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("R/recovery_simulation.R")
RNGkind("L'Ecuyer-CMRG")
local({
  exprs <- parse("R/size_shape_mixing.R")
  is_sim <- vapply(exprs, function(e)
    is.call(e) && identical(e[[1]], as.name("<-")) &&
      identical(e[[2]], as.name("simulate_integrated")), logical(1))
  eval(exprs[[which(is_sim)]], envir = globalenv())
})
K <- n_traits
simulate_A_low <- simulate_replicate
environment(simulate_A_low) <- list2env(list(G_A = 0.15 * G_A),
                                        parent = globalenv())

get_sim <- function(scenario, rep) {
  base <- sub("_n150$", "", scenario)
  sim <- switch(base,
                int60 = simulate_integrated(0.6, rep),
                int20 = simulate_integrated(0.2, rep),
                A = simulate_replicate("A", rep),
                B = simulate_replicate("B", rep),
                Alow = simulate_A_low("A", rep))
  if (grepl("_n150$", scenario)) {
    keep <- (nrow(sim$Y) - 149L):nrow(sim$Y)
    sim$Y <- sim$Y[keep, ]; sim$X <- sim$X[keep, ]; sim$A <- sim$A[keep, keep]
  }
  sim
}

arms <- list(
  trait_h2 = list(),
  size = list(correlation_prior = "size"),
  uni_h2 = list(uni = TRUE))
for (a in c("trait_h2", "size"))
  arms[[paste0(a, "_miss")]] <- c(arms[[a]], list(missing = TRUE))
scenarios <- strsplit(arg_value("--scenarios",
  "int60,int20,A,B,Alow,int60_n150,B_n150"), ",")[[1]]
arm_ids <- strsplit(arg_value("--arms", paste(names(arms), collapse = ",")),
                    ",")[[1]]
stopifnot(all(arm_ids %in% names(arms)))

tasks <- expand.grid(arm = arm_ids, scenario = scenarios,
                     rep = seq_len(reps), stringsAsFactors = FALSE)
tasks <- tasks[!grepl("_miss$", tasks$arm) | tasks$scenario %in% c("int60", "A"), ]
task_file <- function(t)
  file.path(cache_dir, sprintf("%s_rep%02d_%s_%s.rds", t$scenario, t$rep,
                               t$arm, tag))
relative_mse <- function(estimate, truth)
  mean((estimate - truth)^2) / mean(truth^2)
upper <- upper.tri(diag(K))
coverage <- function(draws, truth) {
  q <- apply(draws, 2, stats::quantile, c(0.025, 0.975))
  mean(q[1, ] <= truth & truth <= q[2, ])
}

run_task <- function(t) {
  sim <- get_sim(t$scenario, t$rep)
  arm <- arms[[t$arm]]
  eig <- eigen(sim$A, symmetric = TRUE)
  eigen_A <- list(Q = eig$vectors, lambda = eig$values)
  Y <- sim$Y
  if (isTRUE(arm$uni)) Y <- Y[, 1, drop = FALSE]
  if (isTRUE(arm$missing)) {
    set.seed(sim$seed + 7L)
    Y[sample(length(Y), round(0.1 * length(Y)))] <- NA
    empty <- which(rowSums(!is.na(Y)) == 0L)
    Y[empty, 1] <- sim$Y[empty, 1]
  }
  call <- list(Y, sim$X, sim$A, iter = iter, warmup = warmup, chains = chains,
               cores = chains, refresh = 0, seed = sim$seed, eigen_A = eigen_A,
               show_messages = FALSE)
  if (!isTRUE(arm$uni)) {
    call$correlation_prior <- arm$correlation_prior %||% "lkj"
    call$prior_basis <- "traits"
  }
  elapsed <- system.time(
    fit <- suppressWarnings(do.call(lmm_animal, call)))[["elapsed"]]
  diagnostics <- fit$diagnostic_summary(quiet = TRUE)
  h_true <- diag(sim$G) / diag(sim$G + sim$E)
  common <- data.frame(
    scenario = t$scenario, rep = t$rep, arm = t$arm, n = nrow(Y),
    divergences = sum(diagnostics$num_divergent),
    max_treedepth = sum(diagnostics$num_max_treedepth),
    min_ebfmi = min(diagnostics$ebfmi), time_s = elapsed)

  if (isTRUE(arm$uni)) {
    h <- as.numeric(posterior::as_draws_matrix(fit$draws("h2")))
    s <- posterior::summarise_draws(fit$draws("h2"), rhat = posterior::rhat,
                                    ess = posterior::ess_bulk)
    q <- stats::quantile(h, c(0.025, 0.975))
    row <- cbind(common, data.frame(
      h2_mean_true = h_true[1], h2_mean_est = mean(h),
      h2_rmse = abs(mean(h) - h_true[1]),
      h2_coverage = as.numeric(q[1] <= h_true[1] && h_true[1] <= q[2]),
      h2_interval_width = unname(q[2] - q[1]),
      max_rhat = s$rhat, min_ess = s$ess))
    saveRDS(list(row = row), task_file(t))
    return(invisible(TRUE))
  }

  d <- posterior::as_draws_matrix(fit$draws(c("G", "E")))
  idx <- function(name) as.vector(match(sprintf("%s[%d,%d]", name,
    rep(seq_len(K), K), rep(seq_len(K), each = K)), colnames(d)))
  Gd <- d[, idx("G")]; Ed <- d[, idx("E")]
  G_hat <- matrix(colMeans(Gd), K); E_hat <- matrix(colMeans(Ed), K)
  diag_i <- which(diag(K) == 1)
  h_draws <- Gd[, diag_i] / (Gd[, diag_i] + Ed[, diag_i])
  r_draws <- t(apply(Gd, 1, function(g) stats::cov2cor(matrix(g, K))[upper]))
  r_true <- stats::cov2cor(sim$G)[upper]
  hq <- apply(h_draws, 2, stats::quantile, c(0.025, 0.975))
  ev <- function(M) eigen(M, symmetric = TRUE, only.values = TRUE)$values
  s <- posterior::summarise_draws(fit$draws("G"), rhat = posterior::rhat,
                                  ess = posterior::ess_bulk)
  elpd <- if (isTRUE(arm$missing)) c(NA, NA, NA) else tryCatch({
    l <- suppressWarnings(fit_loo(fit, eigen_A = eigen_A))
    c(l$estimates["elpd_loo", ], max(l$diagnostics$pareto_k))
  }, error = function(e) c(NA, NA, NA))
  row <- cbind(common, data.frame(
    G_relative_mse = relative_mse(G_hat, sim$G),
    E_relative_mse = relative_mse(E_hat, sim$E),
    h2_mean_true = mean(h_true), h2_mean_est = mean(colMeans(h_draws)),
    h2_rmse = sqrt(mean((colMeans(h_draws) - h_true)^2)),
    h2_coverage = coverage(h_draws, h_true),
    h2_interval_width = mean(hq[2, ] - hq[1, ]),
    h2_below_005 = sum(colMeans(h_draws) < 0.05),
    abs_rG_mean_true = mean(abs(r_true)),
    abs_rG_mean_est = mean(abs(colMeans(r_draws))),
    corrG_rmse = sqrt(mean((colMeans(r_draws) - r_true)^2)),
    corrG_coverage = coverage(r_draws, r_true),
    G_lead_eigen_share_true = ev(sim$G)[1] / sum(ev(sim$G)),
    G_lead_eigen_share_est = ev(G_hat)[1] / sum(ev(G_hat)),
    elpd_loo = elpd[[1]], elpd_se = elpd[[2]], max_pareto_k = elpd[[3]],
    max_rhat = max(s$rhat, na.rm = TRUE), min_ess = min(s$ess, na.rm = TRUE)))
  saveRDS(list(row = row), task_file(t))
  invisible(TRUE)
}

done <- file.exists(vapply(seq_len(nrow(tasks)), function(i)
  task_file(tasks[i, ]), character(1)))
pending <- tasks[!done | "--force" %in% args, ]
cat(nrow(tasks), "fits,", nrow(pending), "to run,", parallel, "at a time\n")
if (nrow(pending)) {
  # Compile each model in the parent, so the forked workers find it cached.
  warm <- simulate_integrated(0.6, 1L); w <- 1:60
  for (a in arms[!grepl("_miss$", names(arms))]) {
    Yw <- if (isTRUE(a$uni)) warm$Y[w, 1, drop = FALSE] else warm$Y[w, 1:4]
    call <- list(Yw, warm$X[w, ], warm$A[w, w], iter = 20, warmup = 10,
                 chains = 1, refresh = 0, seed = 1, show_messages = FALSE)
    if (!isTRUE(a$uni)) {
      call$correlation_prior <- a$correlation_prior %||% "lkj"
      call$prior_basis <- "traits"
    }
    invisible(suppressWarnings(do.call(lmm_animal, call)))
  }
  cat("models compiled\n")
  status <- parallel::mclapply(seq_len(nrow(pending)), function(i) {
    t <- pending[i, ]
    tryCatch(run_task(t), error = function(e)
      sprintf("%s rep %d %s: %s", t$scenario, t$rep, t$arm, conditionMessage(e)))
  }, mc.cores = parallel, mc.preschedule = FALSE)
  failed <- Filter(is.character, status)
  if (length(failed)) { cat("Failed fits:\n"); cat(unlist(failed), sep = "\n") }
}

have <- which(file.exists(vapply(seq_len(nrow(tasks)), function(i)
  task_file(tasks[i, ]), character(1))))
all_rows <- lapply(have, function(i) readRDS(task_file(tasks[i, ]))$row)
cols <- unique(unlist(lapply(all_rows, names)))
rows <- do.call(rbind, lapply(all_rows, function(r) {
  r[setdiff(cols, names(r))] <- NA
  r[cols]
}))
write.csv(rows, file.path(out_dir, "prior_basis_replicates.csv"), row.names = FALSE)
numeric_cols <- setdiff(cols, c("scenario", "rep", "arm"))
summary_rows <- stats::aggregate(rows[numeric_cols],
  rows[c("scenario", "arm")], stats::median, na.rm = TRUE)
summary_rows$fits <- stats::aggregate(rows$rep, rows[c("scenario", "arm")],
                                      length)$x
summary_rows$scenario <- factor(summary_rows$scenario, scenarios)
summary_rows$arm <- factor(summary_rows$arm, names(arms))
summary_rows <- summary_rows[order(summary_rows$scenario, summary_rows$arm), ]
write.csv(summary_rows, file.path(out_dir, "prior_basis_replicates_summary.csv"),
          row.names = FALSE)
options(width = 250)
print(format(summary_rows[c("scenario", "arm", "fits", "G_relative_mse",
  "h2_mean_true", "h2_mean_est", "h2_rmse", "h2_coverage", "h2_interval_width",
  "abs_rG_mean_true", "abs_rG_mean_est", "corrG_coverage", "elpd_loo",
  "max_rhat", "min_ess", "divergences", "time_s")], digits = 3),
  row.names = FALSE)

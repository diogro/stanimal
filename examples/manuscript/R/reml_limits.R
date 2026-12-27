# When do REML fits of the multivariate animal model fail? ASReml-R, sommer and
# WOMBAT on simulated data that vary the number of traits, the integration, the
# number of individuals and the heritability.
#
# A failed fit can mean two things: the algorithm stopped short, or the REML
# optimum itself is on the boundary, with a singular G. To tell them apart, the
# script maximizes the exact REML likelihood of each data set. All traits share
# X and are complete, so eigen(A) and the canonical transform of (G, E) split
# the likelihood into K univariate ones, and it is cheap. Every engine's
# estimate is then scored with that same likelihood: `gap` is how far below the
# optimum it is, in log-likelihood units.
#
# Cases: the full factorial of
#   K            2, 3, 6, 9, 12
#   integration  0, 0.2, 0.4, 0.6, 0.8
#   N            150, 300, 600, 1,200
#   h2           0.05, 0.1, 0.2, 0.35, 0.5
# where the integration is that of G, and E is drawn as in R/prior_limits.R, with
# the same integration (--design shared) or without a size axis (--design G_only).
# The exact optimum is
# computed for all of them. The engines run on two planes of it, K x integration
# at N = 600 and h2 = 0.35, and N x h2 at K = 6 and integration 0.4.
# Settings, for each engine:
#   default  the engine's own starting values and iteration limit (WOMBAT needs
#            starting values, and gets half the variance to each effect)
#   helped   started from the phenotypic covariance, 0.3 P for G and 0.7 P for
#            E, with more iterations (ASReml-R 50 and up to four updates,
#            sommer 150)
#
# The stanimal part fits the default prior of lmm_animal() to the same data sets
# as the engines, 4 chains of 1,000 iterations after 1,000 of warm-up.
#
# Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1.
# INDRI_SRC is a checkout of indri, whose engine code writes and reads the
# WOMBAT files; WOMBAT is the binary. ASReml-R has two licence seats, so at most
# --parallel 2 for it.
#   Rscript R/reml_limits.R --part exact  --reps 20 --parallel 100
#   Rscript R/reml_limits.R --part sommer --reps 10 --parallel 60
#   Rscript R/reml_limits.R --part wombat --reps 10 --parallel 60
#   Rscript R/reml_limits.R --part asreml --reps 10 --parallel 2
#   Rscript R/reml_limits.R --part stanimal --reps 10 --parallel 110
#   Rscript R/reml_limits.R --part prior_limits --parallel 60
#   Rscript R/reml_limits.R --part summary
# --design shared (default) gives E a size axis at the integration of G, and
# --design G_only draws E from an LKJ(2) distribution, with no size axis. The first
# writes to R/results/ and the second to R/results/size_in_G_only/, unless --out
# names another folder, and each has its own cache.
# The prior_limits part computes the exact REML optimum of the data sets of
# R/prior_limits.R, where the default prior was already fitted, because some of
# them have a G and a P of different shapes.
# reml_limits_integration.csv is the exact part and its summary run
# again, in its own cache, with --reps 200 on the cases with N = 600, h2 = 0.35
# and 6, 9 or 12 traits.

suppressMessages(library(stanimal))
RNGkind("L'Ecuyer-CMRG")
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1L]
}
part     <- arg_value("--part", "summary")
reps     <- as.integer(arg_value("--reps", 10L))
parallel <- as.integer(arg_value("--parallel", 2L))
limit    <- as.numeric(arg_value("--limit", 1200))      # seconds per fit
only     <- arg_value("--cases", "all")
design   <- match.arg(arg_value("--design", "shared"), c("shared", "G_only"))
out_dir  <- arg_value("--out", if (design == "shared") "R/results" else "R/results/size_in_G_only")
cache_dir <- file.path(Sys.getenv("STANIMAL_MS_CACHE",
                                  path.expand("~/.cache/stanimal-manuscript")),
                       paste0("reml_limits_", design))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cases <- expand.grid(K = c(2L, 3L, 6L, 9L, 12L), integration = c(0, 0.2, 0.4, 0.6, 0.8),
                     N = c(150L, 300L, 600L, 1200L), h2 = c(0.05, 0.1, 0.2, 0.35, 0.5))
cases$case <- seq_len(nrow(cases))
cases$engines <- (cases$N == 600L & cases$h2 == 0.35) |
  (cases$K == 6L & cases$integration == 0.4)
if (only != "all") cases <- cases[cases$case %in% as.integer(strsplit(only, ",")[[1]]), ]

## Simulation ------------------------------------------------------------------

random_correlation <- function(K, integration) {
  if (integration == 0) return(diag(K))
  if (K == 2L) return(matrix(c(1, sqrt(integration), sqrt(integration), 1), 2))
  stats::cov2cor(random_covariance(K, method = "factor", integration = integration))
}
# An unstructured residual correlation matrix, with no size axis: an LKJ(2) draw.
residual_correlation <- function(K)
  stats::cov2cor(random_covariance(K, method = "lkj", lkj_prior = 2))
simulate_case <- function(cs, rep) {
  set.seed(20262000L + 1000L * cs$case + rep)
  n_gen <- 5L; n_breed <- cs$N %/% n_gen; K <- cs$K; n <- cs$N
  ped <- data.frame(id = seq_len(n), sire = NA_integer_, dam = NA_integer_)
  sex <- sample(rep(c("M", "F"), length.out = n))
  for (g in 2:n_gen) {
    kids <- ((g - 1) * n_breed + 1):(g * n_breed)
    pool <- seq_len(min(kids) - 1L)
    ped$sire[kids] <- sample(pool[sex[pool] == "M"], n_breed, TRUE)
    ped$dam[kids]  <- sample(pool[sex[pool] == "F"], n_breed, TRUE)
  }
  A <- as.matrix(makeA(ped))
  R_G <- random_correlation(K, cs$integration)
  R_E <- if (design == "shared") random_correlation(K, cs$integration) else residual_correlation(K)
  v_P <- stats::runif(K, 0.5, 2)
  h2 <- cs$h2 * stats::runif(K, 0.7, 1.3)
  G <- R_G * tcrossprod(sqrt(h2 * v_P)); E <- R_E * tcrossprod(sqrt((1 - h2) * v_P))
  # WOMBAT refuses covariates with zeros unless told what they mean
  X <- cbind(Intercept = 1, sex = ifelse(sex == "M", 0.5, -0.5))
  Y <- X %*% rbind(rep(10, K), seq(-0.5, 0.5, length.out = K)) +
    t(chol(A)) %*% matrix(stats::rnorm(n * K), n) %*% chol(G) +
    matrix(stats::rnorm(n * K), n) %*% chol(E)
  # every engine sees traits with unit residual standard deviation
  residual <- stats::lm.fit(X, Y)$residuals
  s <- apply(residual, 2, stats::sd)
  Y <- sweep(sweep(Y, 2, colMeans(Y)), 2, s, "/")
  dimnames(Y) <- list(as.character(seq_len(n)), sprintf("t%02d", seq_len(K)))
  dimnames(A) <- list(rownames(Y), rownames(Y))
  list(Y = Y, X = X, A = A, G = G / tcrossprod(s), E = E / tcrossprod(s),
       P0 = stats::cor(residual))
}

## Exact REML ------------------------------------------------------------------

reml_setup <- function(sim) {
  e <- eigen(sim$A, symmetric = TRUE)
  list(Y = crossprod(e$vectors, sim$Y), X = crossprod(e$vectors, sim$X), lambda = e$values)
}
# Log likelihood at (G, E), and its gradient with respect to both. G may be
# indefinite as long as every lambda G + E is positive definite.
reml <- function(G, E, s, gradient = FALSE) {
  N <- nrow(s$Y); K <- ncol(s$Y); p <- ncol(s$X)
  L <- tryCatch(t(chol(E)), error = function(e) NULL)
  if (is.null(L)) return(list(value = -Inf))
  Li <- forwardsolve(L, diag(K))
  e <- eigen(Li %*% G %*% t(Li), symmetric = TRUE)
  M <- t(Li) %*% e$vectors
  v <- outer(s$lambda, e$values) + 1
  if (any(v <= 0)) return(list(value = -Inf, d = e$values))
  Yc <- s$Y %*% M; W <- 1 / v
  PY <- Yc; value <- -(N - p) * sum(log(diag(L))) - 0.5 * sum(log(v))
  trG <- trE <- numeric(K)
  for (k in seq_len(K)) {
    XW <- s$X * W[, k]
    C <- chol(crossprod(s$X, XW)); Ci <- chol2inv(C)
    PY[, k] <- W[, k] * Yc[, k] - XW %*% (Ci %*% crossprod(XW, Yc[, k]))
    value <- value - sum(log(diag(C))) - 0.5 * sum(Yc[, k] * PY[, k])
    if (gradient) {
      trE[k] <- sum(W[, k]) - sum(Ci * crossprod(XW))
      trG[k] <- sum(W[, k] * s$lambda) - sum(Ci * crossprod(XW, XW * s$lambda))
    }
  }
  out <- list(value = value, d = e$values)
  if (gradient) {
    out$dG <- M %*% (0.5 * (crossprod(PY, PY * s$lambda) - diag(trG, K))) %*% t(M)
    out$dE <- M %*% (0.5 * (crossprod(PY) - diag(trE, K))) %*% t(M)
  }
  out
}
# Maximum over positive semidefinite G and positive definite E, both through
# Cholesky factors, from several starts.
reml_optimum <- function(sim, s = reml_setup(sim)) {
  K <- ncol(sim$Y); low <- lower.tri(diag(K), diag = TRUE); m <- sum(low)
  unpack <- function(x) { L <- matrix(0, K, K); L[low] <- x; L }
  objective <- function(par) {
    LG <- unpack(par[seq_len(m)]); LE <- unpack(par[m + seq_len(m)])
    r <- reml(tcrossprod(LG), tcrossprod(LE), s, TRUE)
    if (!is.finite(r$value)) return(list(f = 1e10, g = rep(0, 2 * m)))
    list(f = -r$value, g = -2 * c((r$dG %*% LG)[low], (r$dE %*% LE)[low]))
  }
  last <- new.env(); last$par <- NULL
  at <- function(par) {
    if (!identical(par, last$par)) { last$value <- objective(par); last$par <- par }
    last$value
  }
  factor_of <- function(S) t(chol(S + diag(1e-4, K)))[low]
  starts <- list(phenotypic = list(0.3 * sim$P0, 0.7 * sim$P0),
                 diagonal = list(diag(0.5, K), diag(0.5, K)), truth = list(sim$G, sim$E))
  fits <- lapply(starts, function(st) {
    par <- c(factor_of(st[[1]]), factor_of(st[[2]]))
    stats::nlminb(par, function(x) at(x)$f, function(x) at(x)$g,
                  control = list(iter.max = 5000, eval.max = 10000, rel.tol = 1e-12))
  })
  value <- -vapply(fits, `[[`, 0, "objective")
  best <- fits[[which.max(value)]]$par
  G <- tcrossprod(unpack(best[seq_len(m)])); E <- tcrossprod(unpack(best[m + seq_len(m)]))
  r <- reml(G, E, s, TRUE)
  # optimality: no gradient in E or within G, none pointing into the cone
  list(G = G, E = E, value = r$value, d = r$d, spread = max(value) - min(value),
       grad_E = max(abs(r$dE)), grad_G = max(abs(r$dG %*% G)),
       grad_cone = max(eigen(r$dG, symmetric = TRUE, only.values = TRUE)$values))
}

## Engines ---------------------------------------------------------------------
# Each returns G, E, the engine's own convergence verdict and the time.

if (part %in% c("sommer", "wombat")) {
  indri <- new.env()
  sys.source_all <- function(dir) for (f in list.files(file.path(dir, "R"), "[.]R$", full.names = TRUE))
    sys.source(f, indri)
  sys.source_all(Sys.getenv("INDRI_SRC"))
}
start_values <- function(sim) list(G = 0.3 * sim$P0, E = 0.7 * sim$P0)

fit_sommer <- function(sim, setting) {
  # sommer finds the scale of the starting values from the data
  control <- if (setting == "helped")
    list(init = start_values(sim), convergence = list(maxIters = 150L)) else list()
  indri$.indri_sommer_fit(sim$Y, sim$X, indri$indri_a_forms(sim$A, "inverse"), control)
}
fit_wombat <- function(sim, setting) {
  control <- list(wombat = Sys.getenv("WOMBAT"))
  if (setting == "helped") control <- c(control, list(init = start_values(sim)))
  indri$.indri_wombat_fit(sim$Y, sim$X, indri$indri_a_forms(sim$A, "sparse_inverse"), control)
}
sparse_ginv <- function(A) {
  inverse <- solve(A)
  inverse[abs(inverse) < 1e-10 * max(abs(inverse))] <- 0
  lower <- lower.tri(inverse, diag = TRUE) & inverse != 0
  index <- which(lower, arr.ind = TRUE)
  index <- index[order(index[, 1], index[, 2]), , drop = FALSE]
  out <- cbind(Row = index[, 1], Column = index[, 2],
               Ainverse = inverse[index])
  attr(out, "rowNames") <- rownames(A)
  attr(out, "geneticGroups") <- c(0, 0)
  class(out) <- c(class(out), "ginv")
  out
}
fit_asreml <- function(sim, setting) {
  K <- ncol(sim$Y)
  # asreml evaluates its formulas in the global environment
  Ainv_asr <<- sparse_ginv(sim$A)
  asr_data <<- data.frame(id = factor(rownames(sim$Y), levels = rownames(sim$Y)),
                          sex = sim$X[, "sex"], sim$Y)
  rows <- rep(seq_len(K), seq_len(K)); cols <- sequence(seq_len(K))
  helped <- setting == "helped"
  st <- start_values(sim)
  init_G <<- st$G[cbind(rows, cols)]; init_E <<- st$E[cbind(rows, cols)]
  fixed <- stats::as.formula(sprintf("cbind(%s) ~ trait + trait:sex",
                                     paste(colnames(sim$Y), collapse = ", ")), globalenv())
  random <- if (helped) ~ vm(id, Ainv_asr):us(trait, init = init_G) else ~ vm(id, Ainv_asr):us(trait)
  rcov <- if (helped) ~ units:us(trait, init = init_E) else ~ units:us(trait)
  environment(random) <- environment(rcov) <- globalenv()
  time <- system.time({
    fit <- if (helped) asreml::asreml(fixed = fixed, random = random, residual = rcov,
                                      data = asr_data, maxit = 50, trace = FALSE)
           else asreml::asreml(fixed = fixed, random = random, residual = rcov,
                               data = asr_data, trace = FALSE)
    updates <- 0L
    while (helped && !isTRUE(fit$converge) && updates < 4L) {
      fit <- stats::update(fit); updates <- updates + 1L
    }
  })[["elapsed"]]
  vc <- summary(fit)$varcomp
  matrix_of <- function(pattern) {
    x <- vc[grep(pattern, rownames(vc)), "component"]
    S <- matrix(0, K, K); S[cbind(rows, cols)] <- x; S[cbind(cols, rows)] <- x; S
  }
  list(G = matrix_of("^vm\\("), E = matrix_of("^units.*trait!trait"),
       converged = isTRUE(fit$converge), time = time)
}

fit_stanimal <- function(sim, setting) {
  K <- ncol(sim$Y)
  time <- system.time(fit <- suppressWarnings(
    lmm_animal(sim$Y, sim$X, sim$A, iter = 2000, warmup = 1000, chains = 4, cores = 1,
               refresh = 0, seed = 20262100L, show_messages = FALSE)))[["elapsed"]]
  entries <- function(q) sprintf("%s[%d,%d]", q, rep(seq_len(K), K), rep(seq_len(K), each = K))
  G <- unclass(fit$draws("G"))[, , entries("G"), drop = FALSE]      # iteration, chain, entry
  E <- unclass(fit$draws("E"))[, , entries("E"), drop = FALSE]
  flat <- function(d) matrix(d, prod(dim(d)[1:2]))
  g <- flat(G); e <- flat(E); diagonal <- seq(1, K^2, K + 1); upper <- which(upper.tri(diag(K)))
  h2 <- g[, diagonal] / (g[, diagonal] + e[, diagonal])
  r <- matrix(t(apply(g, 1, function(x) stats::cov2cor(matrix(x, K))[upper])), nrow(g))
  canonical <- vapply(round(seq(1, nrow(g), length.out = 1000)), function(i) {
    Li <- solve(t(chol(matrix(g[i, ] + e[i, ], K))))
    min(eigen(Li %*% matrix(g[i, ], K) %*% t(Li), symmetric = TRUE, only.values = TRUE)$values)
  }, 0)
  covered <- function(x, truth) {
    q <- apply(x, 2, stats::quantile, c(0.025, 0.975))
    mean(q[1, ] <= truth & truth <= q[2, ])
  }
  low <- which(lower.tri(diag(K), diag = TRUE))
  rhat <- max(apply(G[, , low, drop = FALSE], 3, posterior::rhat))
  list(G = matrix(colMeans(g), K), E = matrix(colMeans(e), K), time = time,
       converged = rhat <= 1.05,
       extra = list(rhat = rhat, min_ess = min(apply(G[, , low, drop = FALSE], 3, posterior::ess_bulk)),
                    divergences = sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent),
                    h2_coverage = covered(h2, diag(sim$G) / diag(sim$G + sim$E)),
                    r_coverage = covered(r, stats::cov2cor(sim$G)[upper]),
                    r_mean = colMeans(r), min_canonical = stats::quantile(canonical, c(0.025, 0.5, 0.975))))
}

# Canonical heritabilities, the eigenvalues of P^-1 G.
canonical <- function(G, E) {
  Li <- solve(t(chol(G + E)))
  eigen(Li %*% G %*% t(Li), symmetric = TRUE, only.values = TRUE)$values
}
relative_mse <- function(estimate, truth) mean((estimate - truth)^2) / mean(truth^2)

# Run in a child process, so that a crash or an endless fit is one failed row.
guarded <- function(f) {
  job <- parallel::mcparallel({
    notes <- character(0)
    value <- tryCatch(withCallingHandlers(f(), warning = function(w) {
      notes <<- c(notes, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = function(e) list(error = conditionMessage(e)))
    value$notes <- notes
    value
  })
  start <- proc.time()[["elapsed"]]
  out <- parallel::mccollect(job, wait = FALSE, timeout = limit)
  if (is.null(out)) {
    tools::pskill(-job$pid, tools::SIGKILL); tools::pskill(job$pid, tools::SIGKILL)
    parallel::mccollect(job, wait = TRUE)
    return(list(error = "time limit", time = limit))
  }
  parallel::mccollect(job, wait = TRUE)
  if (is.null(out[[1]])) return(list(error = "crashed", time = proc.time()[["elapsed"]] - start))
  out[[1]]
}

task_file <- function(t)
  file.path(cache_dir, sprintf("case%03d_rep%02d_%s_%s.rds", t$case, t$rep, t$engine, t$setting))
run_task <- function(t) {
  cs <- cases[cases$case == t$case, ]
  sim <- simulate_case(cs, t$rep)
  if (t$engine == "exact") {
    time <- system.time(f <- reml_optimum(sim))[["elapsed"]]
    result <- c(f, list(time = time, converged = TRUE, G_true = sim$G, E_true = sim$E))
  } else {
    fit <- guarded(function() get(paste0("fit_", t$engine))(sim, t$setting))
    result <- list(error = fit$error, notes = unique(fit$notes), time = fit$time,
                   converged = fit$converged, G = fit$G, E = fit$E, extra = fit$extra)
    if (is.null(fit$error) && all(is.finite(c(fit$G, fit$E)))) {
      r <- reml(fit$G, fit$E, reml_setup(sim))
      result$value <- r$value; result$d <- r$d
    }
  }
  if (!is.null(result$G)) result$G_mse <- relative_mse(result$G, sim$G)
  saveRDS(c(as.list(cs), as.list(t), result), task_file(t))
  TRUE
}

if (part == "prior_limits") {
  for (x in parse("R/prior_limits.R"))
    if (is.call(x) && identical(x[[1]], as.name("<-")) &&
        as.character(x[[2]])[1] %in% c("random_correlation", "residual_correlation", "contrast",
                                       "simulate_case")) eval(x)
  fits <- read.csv(file.path(out_dir, "prior_limits.csv"))
  fits <- fits[fits$arm == "default", ]
  rows <- parallel::mclapply(seq_len(nrow(fits)), function(i) {
    f <- fits[i, ]
    sim <- simulate_case(f[c("case", "K", "N", "h2", "integration", "pattern")], f$rep)
    stopifnot(abs(mean(diag(sim$G) / diag(sim$G + sim$E)) - f$h2_true) < 1e-8)
    residual <- stats::lm.fit(sim$X, sim$Y)$residuals
    s <- apply(residual, 2, stats::sd); ss <- tcrossprod(s)
    o <- reml_optimum(list(Y = sweep(sim$Y, 2, s, "/"), X = sim$X, A = as.matrix(sim$A),
                           G = sim$G / ss, E = sim$E / ss, P0 = stats::cor(residual)))
    G <- o$G * ss; E <- o$E * ss; h <- range(canonical(G, E)); up <- upper.tri(G)
    r_true <- stats::cov2cor(sim$G)[up]; r_hat <- stats::cov2cor(G)[up]
    data.frame(f[c("case", "varied", "h2", "N", "K", "integration", "pattern", "rep")],
               boundary = h[1] < 1e-5 | h[2] > 1 - 1e-5, h2_true = f$h2_true,
               default_G_mse = f$G_mse, reml_G_mse = relative_mse(G, sim$G),
               default_h2 = f$h2_est, reml_h2 = mean(diag(G) / diag(G + E)),
               default_r_rmse = f$r_rmse, reml_r_rmse = sqrt(mean((r_hat - r_true)^2)))
  }, mc.cores = parallel, mc.preschedule = FALSE)
  write.csv(do.call(rbind, rows), file.path(out_dir, "reml_prior_limits.csv"), row.names = FALSE)
} else if (part != "summary") {
  settings <- if (part %in% c("exact", "stanimal")) part else c("default", "helped")
  if (part == "stanimal") {
    # compile in the parent, so the workers find the program in the cache
    warm <- simulate_case(list(case = 0L, K = 2L, N = 150L, h2 = 0.35, integration = 0.4), 1L)
    invisible(suppressWarnings(lmm_animal(warm$Y, warm$X, warm$A, iter = 20, warmup = 10, chains = 1,
                                          refresh = 0, show_messages = FALSE)))
  }
  use <- if (part == "exact") cases$case else cases$case[cases$engines]
  tasks <- expand.grid(rep = seq_len(reps), setting = settings, case = use,
                       engine = part, stringsAsFactors = FALSE)
  files <- vapply(seq_len(nrow(tasks)), function(i) task_file(tasks[i, ]), "")
  pending <- tasks[!file.exists(files), ]
  cat(part, ":", nrow(tasks), "tasks,", nrow(pending), "to run\n")
  row <- match(pending$case, cases$case)
  # largest first, but complete replicates first for the licensed engine
  size <- cases$K[row]^3 * cases$N[row]
  pending <- pending[if (part == "asreml") order(pending$rep, size) else order(-size), ]
  if (part == "asreml") { stopifnot(parallel <= 2L); requireNamespace("asreml") }
  status <- parallel::mclapply(seq_len(nrow(pending)), function(i)
    tryCatch(run_task(pending[i, ]), error = function(e)
      sprintf("case %d rep %d: %s", pending$case[i], pending$rep[i], conditionMessage(e))),
    mc.cores = parallel, mc.preschedule = FALSE)
  bad <- Filter(function(x) !isTRUE(x), status)
  if (length(bad)) cat("Failed tasks:", unlist(lapply(bad, as.character)), sep = "\n")
}

## Summary ---------------------------------------------------------------------
# reml_limits_exact.csv  one row per data set, with the exact optimum. The
#                        canonical heritabilities are the eigenvalues of
#                        P^-1 G. One at 0 is a singular G and one at 1 a
#                        singular E, and either puts the optimum on the
#                        boundary.
# reml_limits.csv        one row per engine fit.

if (part == "summary") {
  first <- function(x, default = NA) if (is.null(x)) default else x[1]
  results <- lapply(list.files(cache_dir, "[.]rds$", full.names = TRUE), readRDS)
  is_exact <- vapply(results, function(r) r$engine == "exact", TRUE)
  key <- function(r) data.frame(case = r$case, rep = r$rep, K = r$K, N = r$N, h2 = r$h2,
                                integration = r$integration)
  exact <- do.call(rbind, lapply(results[is_exact], function(r) {
    h <- canonical(r$G, r$E)
    data.frame(key(r), engines = r$engines, loglik = r$value,
               G_singular = min(h) < 1e-5, E_singular = max(h) > 1 - 1e-5,
               null_directions = sum(h < 1e-5), min_canonical_h2 = min(h),
               true_min_canonical_h2 = min(canonical(r$G_true, r$E_true)),
               start_spread = r$spread, G_mse = r$G_mse)
  }))
  exact$boundary <- exact$G_singular | exact$E_singular
  write.csv(exact, file.path(out_dir, "reml_limits_exact.csv"), row.names = FALSE)
  cat("exact:", nrow(exact), "data sets, largest spread between starts",
      max(exact$start_spread), "\n")
  if (all(is_exact)) quit(save = "no")
  is_stan <- vapply(results, function(r) r$engine == "stanimal", TRUE)
  # reml_limits_stanimal.csv: the default prior and the optimum on the same data
  index <- setNames(which(is_exact), paste(exact$case, exact$rep))
  if (any(is_stan)) {
    stan <- do.call(rbind, lapply(results[is_stan], function(r) {
      if (!is.null(r$error)) return(data.frame(key(r), error = r$error)[0, ])
      o <- results[[index[[paste(r$case, r$rep)]]]]
      up <- upper.tri(r$G); r_true <- stats::cov2cor(o$G_true)[up]
      h2 <- function(G, E) mean(diag(G) / diag(G + E))
      r_reml <- stats::cov2cor(o$G)[up]
      data.frame(key(r), boundary = exact$boundary[match(paste(r$case, r$rep), names(index))],
                 rhat = r$extra$rhat, min_ess = r$extra$min_ess, divergences = r$extra$divergences,
                 time_s = r$time, G_mse = r$G_mse, reml_G_mse = o$G_mse,
                 h2_true = h2(o$G_true, o$E_true), h2_est = h2(r$G, r$E), reml_h2 = h2(o$G, o$E),
                 r_rmse = sqrt(mean((r$extra$r_mean - r_true)^2)),
                 reml_r_rmse = sqrt(mean((r_reml - r_true)^2)),
                 reml_r_extreme = mean(abs(r_reml) > 0.99),
                 h2_coverage = r$extra$h2_coverage, r_coverage = r$extra$r_coverage,
                 min_canonical_true = min(canonical(o$G_true, o$E_true)),
                 min_canonical_low = r$extra$min_canonical[[1]], min_canonical = r$extra$min_canonical[[2]],
                 min_canonical_high = r$extra$min_canonical[[3]])
    }))
    write.csv(stan, file.path(out_dir, "reml_limits_stanimal.csv"), row.names = FALSE)
    cat("stanimal:", nrow(stan), "of", sum(is_stan), "fits without error\n")
  }
  fits <- do.call(rbind, lapply(results[!is_exact & !is_stan], function(r) data.frame(
    key(r), engine = r$engine, setting = r$setting, converged = first(r$converged),
    loglik = first(r$value), min_canonical_h2 = if (is.null(r$value)) NA else min(canonical(r$G, r$E)),
    G_mse = first(r$G_mse), time_s = first(r$time),
    error = substr(gsub("[\r\n,\" ]+", " ", first(r$error, "")), 1, 200))))
  row <- match(paste(fits$case, fits$rep), paste(exact$case, exact$rep))
  fits$boundary <- exact$boundary[row]
  fits$gap <- exact$loglik[row] - fits$loglik
  fits$G_mse_optimum <- exact$G_mse[row]
  fits$outcome <- with(fits, ifelse(error == "time limit", "time limit",
    ifelse(error != "" | is.na(loglik), "error",
    ifelse(!converged %in% TRUE, "not converged",
    ifelse(gap > 0.1, "converged short of the optimum", "converged")))))
  write.csv(fits, file.path(out_dir, "reml_limits.csv"), row.names = FALSE)
  options(width = 160)
  print(with(fits, table(outcome, paste(engine, setting), ifelse(boundary, "boundary", "interior"))))
}

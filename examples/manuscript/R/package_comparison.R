# Package comparison: eight engines, six traits, twenty simulated data sets
#
# Simulates six genetically correlated traits with a known G and E on a
# five-generation pedigree of 500, then fits the same multivariate animal model
# with four samplers (stanimal, brms, MCMCglmm and BGLR) and four REML engines
# (stanimal's lmm_animal_reml(), sommer, ASReml-R and WOMBAT), and compares each
# estimate with the simulated truth. G and E are the same in every replicate;
# each replicate draws its own pedigree, fixed-effect design and data.
# Replicate 1 reproduces the single data set of earlier versions of this script
# (seeds 1234 and 4321, samplers 20261109-20261111).
#
# Per replicate and engine:
#   - relative MSE of G, E, h2 and corrG against the truth;
#   - minimum bulk ESS across the unique entries of G (Bayesian only), computed
#     with the chain structure kept, and divergent transitions (stanimal, brms);
#   - wall time of the fit call.
# The summary gives the median and range over replicates of each, and of the
# effective draws per second and its ratio to stanimal's.
#
# The four samplers run under the same conditions: four chains in parallel on
# four cores, each retaining 1,000 draws. stanimal and brms do this themselves;
# MCMCglmm and BGLR are run as four forked chains. Burn-in is discarded for
# every engine (BGLR writes it to its sample files, so it is dropped here).
# Compilation and the inverse relationship matrix are prepared outside the
# timer. Replicates run in parallel (--parallel of them, four cores each), so
# timings are taken on a shared machine, within its core budget.
#
# ASReml-R has a limited number of licence seats, so its fits do not run in the
# parallel workers: after the other engines finish, one sequential loop fits
# ASReml-R to every replicate. Do not run ASReml elsewhere at the same time.
#
# WOMBAT is a standalone program for Linux and Windows. A second sequential loop
# runs it through the engine code of the indri package, which writes its data,
# inverse relationship and parameter files and reads its estimates. It needs
# INDRI_SRC, a checkout of indri, and WOMBAT, the binary, and is skipped without
# them. Only the run of the program is timed, with one thread.
#
# The REML fits of stanimal (engine "stanimal_reml") need stanimal 0.11.0 or
# newer and run last, one at a time on one thread. Their time includes the
# eigendecomposition of A, which is part of the call.
#
# Every engine has its own cache files, apart from the samplers and sommer, which
# share one, so adding an engine does not rerun the others.
#
# Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1, so
# that each chain uses one core.
#
# Run from the manuscript root:
#   Rscript R/package_comparison.R --reps 20 --parallel 12
# Each replicate is cached in $STANIMAL_MS_CACHE/package_comparison/ and
# skipped on a re-run unless --force is passed. Writes
# R/results/package_comparison_replicates.csv (one row per replicate and
# engine), R/results/package_comparison.csv (the summary) and
# R/results/package_comparison_meta.csv.

suppressMessages(library(stanimal))

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(as.integer(default))
  as.integer(args[i + 1L])
}
n_reps   <- arg_value("--reps", 20L)
parallel <- arg_value("--parallel", 12L)
force    <- "--force" %in% args
n_traits <- 6L
n_chains <- 4L

results_dir <- file.path("R", "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
cache_dir <- file.path(Sys.getenv("STANIMAL_MS_CACHE",
                                  path.expand("~/.cache/stanimal-manuscript")),
                       "package_comparison")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
rep_file <- function(r, what = "samplers")
  file.path(cache_dir, sprintf("rep%02d_%s.rds", r, what))

traits <- paste0("t", seq_len(n_traits))
response <- sprintf("cbind(%s)", paste(traits, collapse = ", "))

## Simulation ----------------------------------------------------------------
# Deterministic in the replicate. The truth is drawn from seed 4321 every time,
# so it is the same in every replicate; replicate 1 then continues that stream
# for the data, as the single-data-set version did, and the others reseed.

simulate_replicate <- function(r) {
  # The single-data-set script simulated under the default Mersenne-Twister
  # generator; the parallel workers run under L'Ecuyer, so switch for the
  # simulation and switch back for the samplers.
  previous <- RNGkind()[1]
  on.exit(RNGkind(previous), add = TRUE)
  set.seed(1234L + r - 1L, kind = "Mersenne-Twister")
  n_gen <- 5; n_breed <- 100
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

  set.seed(4321)
  G <- random_covariance(n_traits, min_var = 0.7, max_var = 1.3,
                         trait_names = traits)
  E <- random_covariance(n_traits, min_var = 0.7, max_var = 1.3,
                         trait_names = traits)
  if (r > 1L) set.seed(20261400L + r)

  n <- nrow(A)
  X <- cbind(Intercept = 1, sex = rbinom(n, 1, 0.5),
             age = round(rnorm(n, 3, 0.5), 2))
  B <- rbind(rep(10, n_traits), rep(1.5, n_traits), rep(0.4, n_traits))
  Y <- X %*% B +
    t(chol(A)) %*% matrix(rnorm(n * n_traits), n) %*% chol(G) +
    matrix(rnorm(n * n_traits), n) %*% chol(E)
  colnames(Y) <- traits
  dat <- data.frame(id = factor(ped$id), sex = X[, "sex"], age = X[, "age"], Y)
  rownames(dat) <- as.character(dat$id)
  list(ped = ped, A = A, G = G, E = E, X = X, Y = Y, dat = dat, n = n)
}

# Sampler seeds: replicate 1 keeps the original ones.
sampler_seed <- function(base, r) base + 1000L * (r - 1L)

## Comparison helpers --------------------------------------------------------

lower2mat <- function(x, k) {
  m <- matrix(0, k, k)
  rows <- rep(seq_len(k), seq_len(k))
  cols <- sequence(seq_len(k))
  m[cbind(rows, cols)] <- x
  m[upper.tri(m)] <- t(m)[upper.tri(m)]
  m
}

corr_of <- function(S) {
  if (nrow(S) < 2L) return(numeric(0))
  cov2cor(S)[upper.tri(S)]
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

relative_mse <- function(estimate, truth)
  mean((estimate - truth)^2) / mean(truth^2)

compare <- function(sim, engine, G_hat, E_hat, elapsed = NA_real_,
                    min_ess = NA_real_, n_draws = NA_real_,
                    divergences = NA_real_) {
  ok <- !is.null(G_hat) && !is.null(E_hat) && !anyNA(G_hat) && !anyNA(E_hat)
  na <- NA_real_
  data.frame(
    engine = engine,
    G_relative_mse = if (ok) relative_mse(G_hat, sim$G) else na,
    E_relative_mse = if (ok) relative_mse(E_hat, sim$E) else na,
    h2_relative_mse = if (ok) relative_mse(
      diag(G_hat) / diag(G_hat + E_hat),
      diag(sim$G) / diag(sim$G + sim$E)) else na,
    corrG_relative_mse = if (ok) relative_mse(corr_of(G_hat), corr_of(sim$G))
      else na,
    min_ess = min_ess, ess_ratio = min_ess / n_draws, time_s = elapsed,
    divergences = divergences)
}

# Minimum bulk ESS over the unique entries of G. `chains` is a list with one
# draws-by-entries matrix per chain; ess_bulk gets an iterations-by-chains
# matrix, so between-chain disagreement counts against the ESS.
ess_min <- function(chains) {
  n_par <- ncol(chains[[1]])
  values <- vapply(seq_len(n_par), function(j)
    posterior::ess_bulk(sapply(chains, function(ch) ch[, j])), numeric(1))
  if (all(is.na(values))) return(NA_real_)
  min(values, na.rm = TRUE)
}
lower_idx <- function(k) which(lower.tri(diag(k), diag = TRUE))

has_brms <- requireNamespace("brms", quietly = TRUE)
has_bglr <- requireNamespace("BGLR", quietly = TRUE)
suppressMessages(library(MCMCglmm))
suppressMessages(library(sommer))

brms_formula <- if (has_brms) brms::bf(
  as.formula(paste0("mvbind(", paste(traits, collapse = ", "),
                    ") ~ sex + age + (1 | p | gr(id, cov = A))"))) +
  brms::set_rescor(TRUE) else NULL

## The four samplers and sommer, for one replicate ------------------------------

fit_samplers <- function(r, brms_compiled) {
  sim <- simulate_replicate(r)
  dat <- sim$dat
  ped <- sim$ped
  A <- sim$A
  results <- list()
  extra <- list()

  # stanimal
  design <- animal_design(reformulate(c("sex", "age"), response = response),
                          dat, pedigree = ped)
  time_stan <- system.time(
    fit_stan <- lmm_animal(design$Y, design$X, design$A,
                           iter = 2000, warmup = 1000, chains = n_chains,
                           cores = n_chains, refresh = 0,
                           seed = sampler_seed(20261109L, r),
                           show_messages = FALSE))
  g_arr <- posterior::as_draws_array(fit_stan$draws(variables = "G"))
  g_vars <- sprintf("G[%d,%d]", row(diag(n_traits))[lower_idx(n_traits)],
                    col(diag(n_traits))[lower_idx(n_traits)])
  stan_chains <- lapply(seq_len(dim(g_arr)[2]), function(ch)
    unclass(g_arr)[, ch, g_vars])
  results$stanimal <- compare(
    sim, "stanimal", draws_mean(fit_stan, "G"), draws_mean(fit_stan, "E"),
    elapsed = time_stan[["elapsed"]], min_ess = ess_min(stan_chains),
    n_draws = sum(sapply(stan_chains, nrow)),
    divergences = sum(fit_stan$diagnostic_summary(quiet = TRUE)$num_divergent))

  # brms: the same model in Stan, sampling the N x K breeding values as
  # parameters. Default priors (student-t on the standard deviations, LKJ(1) on
  # both correlation matrices) and default adapt_delta.
  if (!is.null(brms_compiled)) {
    A_brms <- A[as.character(dat$id), as.character(dat$id)]
    time_brms <- system.time(
      fit_brms <- update(brms_compiled, newdata = dat,
                         data2 = list(A = A_brms), recompile = FALSE,
                         iter = 2000, warmup = 1000, chains = n_chains,
                         cores = n_chains, seed = sampler_seed(20261111L, r),
                         refresh = 0, silent = 2))
    # every replicate labels its animals 1..500, so a fit that kept the
    # compiled object's relationship matrix would not fail on its own
    stopifnot(isTRUE(all.equal(unname(as.matrix(fit_brms$data2$A)),
                               unname(A_brms))))
    d_brms <- posterior::as_draws_array(fit_brms)
    sd_name <- function(k) sprintf("sd_id__%s_Intercept", traits[k])
    cor_name <- function(k, l) sprintf("cor_id__%s_Intercept__%s_Intercept",
                                       traits[min(k, l)], traits[max(k, l)])
    pairs <- which(lower.tri(diag(n_traits), diag = TRUE), arr.ind = TRUE)
    brms_chains <- lapply(seq_len(dim(d_brms)[2]), function(ch) {
      x <- unclass(d_brms)[, ch, ]
      sapply(seq_len(nrow(pairs)), function(i) {
        k <- pairs[i, 1]; l <- pairs[i, 2]
        if (k == l) x[, sd_name(k)]^2 else
          x[, sd_name(k)] * x[, sd_name(l)] * x[, cor_name(k, l)]
      })
    })
    # Posterior means of G and E from the draws. brms::VarCorr() computes the
    # same means but stops when a correlation draw falls past -1 in floating
    # point, which happened in two replicates; how far it went is recorded.
    m_brms <- as.matrix(posterior::as_draws_matrix(d_brms))
    mean_cov <- function(sd_of, cor_of) {
      out <- matrix(0, n_traits, n_traits)
      for (k in seq_len(n_traits)) for (l in seq_len(k)) {
        v <- if (k == l) m_brms[, sd_of(k)]^2 else
          m_brms[, sd_of(k)] * m_brms[, sd_of(l)] * m_brms[, cor_of(k, l)]
        out[k, l] <- out[l, k] <- mean(v)
      }
      out
    }
    G_brms <- mean_cov(sd_name, cor_name)
    E_brms <- mean_cov(function(k) sprintf("sigma_%s", traits[k]),
                       function(k, l) sprintf("rescor__%s__%s",
                                              traits[min(k, l)],
                                              traits[max(k, l)]))
    cor_draws <- m_brms[, grep("^(cor_id__|rescor__)", colnames(m_brms)),
                        drop = FALSE]
    # NaN draws mean a chain degenerated; the overshoot is over finite draws
    extra$brms_cor_nonfinite <- sum(!is.finite(cor_draws))
    extra$brms_cor_overshoot <- max(0, abs(cor_draws[is.finite(cor_draws)]) - 1)
    results$brms <- compare(
      sim, "brms", G_brms, E_brms,
      elapsed = time_brms[["elapsed"]], min_ess = ess_min(brms_chains),
      n_draws = sum(sapply(brms_chains, nrow)),
      divergences = sum(brms::nuts_params(fit_brms,
                                          pars = "divergent__")$Value))
  }

  # MCMCglmm: inverse-Wishart priors with nu = K, whose marginal prior on each
  # correlation is arcsine-shaped (densest at +-1).
  prior <- list(G = list(G = list(V = diag(n_traits) * 0.5, nu = n_traits)),
                R = list(R = list(V = diag(n_traits) * 0.5, nu = n_traits)))
  Ainv_mcmc <- MCMCglmm::inverseA(ped[, 1:3])$Ainv
  set.seed(sampler_seed(20261109L, r))
  time_mcmc <- system.time(
    fits_mcmc <- parallel::mclapply(seq_len(n_chains), function(ch)
      MCMCglmm(as.formula(paste(response,
                                "~ trait + trait:sex + trait:age - 1")),
               random   = ~ us(trait):id,
               rcov     = ~ us(trait):units,
               ginverse = list(id = Ainv_mcmc),
               family   = rep("gaussian", n_traits),
               prior = prior, data = dat,
               nitt = 13000, burnin = 3000, thin = 10,
               verbose = FALSE),
      mc.cores = n_chains, mc.set.seed = TRUE))
  k2 <- n_traits^2
  mcmc_chains <- lapply(fits_mcmc, function(f)
    as.matrix(f$VCV)[, seq_len(k2), drop = FALSE][, lower_idx(n_traits)])
  vcv_all <- do.call(rbind, lapply(fits_mcmc, function(f) as.matrix(f$VCV)))
  results$MCMCglmm <- compare(
    sim, "MCMCglmm",
    matrix(colMeans(vcv_all[, seq_len(k2)]), n_traits),
    matrix(colMeans(vcv_all[, k2 + seq_len(k2)]), n_traits),
    elapsed = time_mcmc[["elapsed"]],
    min_ess = ess_min(mcmc_chains), n_draws = sum(sapply(mcmc_chains, nrow)))

  # BGLR
  if (has_bglr) {
    X_bglr <- model.matrix(~ sex + age, dat)
    A_dat <- A[match(as.character(dat$id), rownames(A)),
               match(as.character(dat$id), rownames(A))]
    prior_cov <- list(type = "UN", df0 = n_traits + 3,
                      S0 = 2 * diag(n_traits))
    # one directory per replicate: the forked workers share tempdir()
    bglr_dir <- file.path(tempdir(), sprintf("bglr_rep%02d", r))
    dir.create(bglr_dir, showWarnings = FALSE)
    bglr_prefix <- function(ch) file.path(bglr_dir, sprintf("ch%d_", ch))
    set.seed(sampler_seed(20261110L, r))
    time_bglr <- system.time(
      fits_bglr <- parallel::mclapply(seq_len(n_chains), function(ch)
        BGLR::Multitrait(
          y = as.matrix(dat[traits]),
          ETA = list(list(X = X_bglr, model = "FIXED"),
                     list(K = A_dat, model = "RKHS", Cov = prior_cov)),
          intercept = FALSE, resCov = prior_cov,
          nIter = 13000, burnIn = 3000, thin = 10,
          saveAt = bglr_prefix(ch), verbose = FALSE),
        mc.cores = n_chains, mc.set.seed = TRUE))
    # BGLR writes every thinned iteration, burn-in included, to its sample
    # files: 13000 / 10 = 1300 rows, of which the first 3000 / 10 = 300 are
    # burn-in. Keep the 1,000 retained draws per chain.
    n_burn <- 3000 / 10
    bglr_chains <- lapply(seq_len(n_chains), function(ch) {
      f <- Sys.glob(paste0(bglr_prefix(ch), "Omega_*.dat"))
      m <- as.matrix(read.table(f[1]))
      m[-seq_len(n_burn), , drop = FALSE]
    })
    stopifnot(ncol(bglr_chains[[1]]) == n_traits * (n_traits + 1) / 2)
    mean_of <- function(get) Reduce(`+`, lapply(fits_bglr, get)) / n_chains
    # The order of the entries in the sample file is not documented: of the
    # two triangle orders, record how close the closer one comes to the
    # posterior mean BGLR reports. ESS is a minimum over entries and does not
    # depend on the order, but this guards against a misread file.
    omega_hat <- mean_of(function(f) f$ETA[[2]]$Cov$Omega)
    draw_means <- colMeans(do.call(rbind, bglr_chains))
    extra$bglr_order_error <- min(
      max(abs(draw_means - omega_hat[lower_idx(n_traits)])),
      max(abs(draw_means - omega_hat[upper.tri(omega_hat, diag = TRUE)])))
    results$BGLR <- compare(
      sim, "BGLR", omega_hat, mean_of(function(f) f$resCov$R),
      elapsed = time_bglr[["elapsed"]], min_ess = ess_min(bglr_chains),
      n_draws = sum(sapply(bglr_chains, nrow)))
    unlink(bglr_dir, recursive = TRUE)
  }

  # sommer
  Ainv <- solve(A)
  attr(Ainv, "inverse") <- TRUE
  long_sommer <- data.frame(
    id = factor(rep(dat$id, n_traits)),
    trait = factor(rep(traits, each = nrow(dat)), levels = traits),
    value = unlist(dat[traits], use.names = FALSE),
    sex = rep(dat$sex, n_traits),
    age = rep(dat$age, n_traits),
    record = rep(seq_len(nrow(dat)), n_traits))
  time_sommer <- system.time(
    fit_sommer <- mmes(
      value ~ 0 + trait + trait:sex + trait:age,
      random = ~ vsm(usm(trait), ism(id), Gu = Ainv),
      rcov   = ~ vsm(usm(trait), ism(record)),
      data = long_sommer,
      control = mmes_control(diagnostics = list(verbose = FALSE))))
  results$sommer <- compare(sim, "sommer",
                            covmatrix_mmes(fit_sommer, 1)$covariance,
                            covmatrix_mmes(fit_sommer, 2)$covariance,
                            elapsed = time_sommer[["elapsed"]])

  out <- do.call(rbind, results)
  out$rep <- r
  saveRDS(list(results = out, extra = extra), rep_file(r))
  invisible(TRUE)
}

## ASReml-R, for one replicate (run sequentially) --------------------------------

# asreml() evaluates the names in its formulas in the global environment, not
# in the calling function, so the starting values and the inverse relationship
# matrix live there.
init_cov <- function(k) {
  m <- diag(k)
  m[cbind(rep(seq_len(k), seq_len(k)), sequence(seq_len(k)))]
}

fit_asreml <- function(r) {
  sim <- simulate_replicate(r)
  assign("Ainv_asr", sparse_ginv(sim$A), envir = globalenv())
  dat <- sim$dat
  time_asr <- system.time({
    fit_asr <- suppressWarnings(asreml::asreml(
      fixed  = as.formula(paste(response, "~ trait + trait:sex + trait:age")),
      random = ~ vm(id, Ainv_asr):us(trait, init = init_cov(n_traits)),
      rcov   = ~ units:us(trait, init = init_cov(n_traits)),
      data = dat))
    fit_asr <- update(fit_asr)
  })
  vc <- summary(fit_asr)$varcomp
  out <- compare(
    sim, "asreml",
    lower2mat(vc[grep("^vm\\(", rownames(vc)), 1], n_traits),
    lower2mat(vc[grep("^units.*trait!trait", rownames(vc)), 1], n_traits),
    elapsed = time_asr[["elapsed"]])
  out$rep <- r
  saveRDS(list(results = out), rep_file(r, "asreml"))
  invisible(TRUE)
}

## WOMBAT, for one replicate (run sequentially) ---------------------------------

wombat_binary <- Sys.getenv("WOMBAT")
indri_src <- Sys.getenv("INDRI_SRC")
has_wombat <- nzchar(wombat_binary) && file.exists(wombat_binary) && dir.exists(indri_src)

fit_wombat <- function(r) {
  indri <- new.env()
  for (f in list.files(file.path(indri_src, "R"), "[.]R$", full.names = TRUE))
    sys.source(f, indri)
  sim <- simulate_replicate(r)
  Y <- sim$Y
  rownames(Y) <- rownames(sim$A) <- colnames(sim$A) <- as.character(sim$dat$id)
  # WOMBAT refuses a covariate with zeros, so sex is centered at 0.5
  X <- sim$X
  X[, "sex"] <- X[, "sex"] - 0.5
  # starting values: half of the phenotypic variance to each effect
  half <- diag(apply(stats::lm.fit(X, Y)$residuals, 2, stats::var) / 2)
  forms <- indri$indri_a_forms(sim$A, "sparse_inverse")
  fit <- indri$.indri_wombat_fit(
    Y, X, forms, list(wombat = wombat_binary, init = list(G = half, E = half)))
  out <- compare(sim, "wombat", unname(fit$G), unname(fit$E), elapsed = fit$time)
  out$rep <- r
  saveRDS(list(results = out, converged = fit$converged), rep_file(r, "wombat"))
  invisible(TRUE)
}

## REML with stanimal, for one replicate (run sequentially) ----------------------

fit_stanimal_reml <- function(r) {
  sim <- simulate_replicate(r)
  design <- animal_design(reformulate(c("sex", "age"), response = response),
                          sim$dat, pedigree = sim$ped)
  time_reml <- system.time(
    fit <- lmm_animal_reml(design$Y, design$X, design$A))
  out <- compare(sim, "stanimal_reml", fit$G, fit$E,
                 elapsed = time_reml[["elapsed"]])
  out$rep <- r
  # smallest eigenvalue of G relative to the largest: zero when G is singular
  values <- eigen(fit$G, symmetric = TRUE, only.values = TRUE)$values
  saveRDS(list(results = out, converged = fit$converged, loglik = fit$loglik,
               eigen_ratio = min(values) / max(values), G = fit$G, E = fit$E,
               version = as.character(packageVersion("stanimal"))),
          rep_file(r, "stanimal_reml"))
  invisible(TRUE)
}

## Run ---------------------------------------------------------------------------

reps <- seq_len(n_reps)
pending <- reps[force | !file.exists(vapply(reps, rep_file, character(1)))]
cat(n_reps, "replicates,", length(pending), "to fit,", parallel,
    "at a time\n")

if (length(pending)) {
  # Compile outside the timers and before forking, so no worker compiles.
  warm <- simulate_replicate(1L)
  design <- animal_design(reformulate(c("sex", "age"), response = response),
                          warm$dat, pedigree = warm$ped)
  invisible(suppressWarnings(lmm_animal(design$Y, design$X, design$A,
                                        iter = 20, warmup = 10, chains = 1,
                                        refresh = 0, seed = 1,
                                        show_messages = FALSE)))
  # chains = 0 builds the brms model without sampling
  brms_compiled <- if (has_brms) brms::brm(
    brms_formula, data = warm$dat,
    data2 = list(A = warm$A[as.character(warm$dat$id),
                            as.character(warm$dat$id)]),
    family = gaussian(), chains = 0, backend = "cmdstanr", silent = 2,
    refresh = 0) else NULL
  if (!has_brms) message("brms is not installed; it is skipped")
  if (!has_bglr) message("BGLR is not installed; it is skipped")

  RNGkind("L'Ecuyer-CMRG")
  status <- parallel::mclapply(pending, function(r)
    tryCatch(fit_samplers(r, brms_compiled), error = function(e)
      sprintf("replicate %d: %s", r, conditionMessage(e))),
    mc.cores = parallel, mc.preschedule = FALSE)
  failed <- Filter(is.character, status)
  if (length(failed)) {
    cat("Failed replicates:\n"); cat(unlist(failed), sep = "\n")
  }
}

has_asreml <- requireNamespace("asreml", quietly = TRUE)
if (has_asreml) {
  # loading asreml takes a licence seat, so only when there is something to fit
  todo <- reps[force | !file.exists(vapply(reps, rep_file, "", what = "asreml"))]
  if (length(todo)) suppressMessages(library(asreml))
  for (r in todo) fit_asreml(r)
} else {
  message("asreml is not installed; it is licensed and not on CRAN, so the ",
          "ASReml-R fits are skipped")
}

if (has_wombat) {
  for (r in reps)
    if (force || !file.exists(rep_file(r, "wombat"))) fit_wombat(r)
} else {
  message("WOMBAT or INDRI_SRC is not set, so the WOMBAT fits are skipped")
}

todo <- reps[force |
               !file.exists(vapply(reps, rep_file, "", what = "stanimal_reml"))]
if (length(todo)) {
  # one untimed fit, so that loading compiled code is not in the first time
  warm <- simulate_replicate(1L)
  invisible(lmm_animal_reml(warm$Y, warm$X, warm$A))
  for (r in todo) fit_stanimal_reml(r)
}

## Tables ------------------------------------------------------------------------

have <- file.exists(vapply(reps, rep_file, character(1)))
if (!all(have))
  stop(sum(!have), " replicates are missing; re-run to complete them.",
       call. = FALSE)
cached <- lapply(reps, function(r) readRDS(rep_file(r)))
rows <- do.call(rbind, lapply(cached, `[[`, "results"))
if (has_asreml)
  rows <- rbind(rows, do.call(rbind, lapply(reps, function(r)
    readRDS(rep_file(r, "asreml"))$results)))
if (all(file.exists(vapply(reps, rep_file, "", what = "wombat")))) {
  wombat <- lapply(reps, function(r) readRDS(rep_file(r, "wombat")))
  cat("WOMBAT converged in", sum(vapply(wombat, `[[`, TRUE, "converged")), "of",
      length(wombat), "replicates\n")
  rows <- rbind(rows, do.call(rbind, lapply(wombat, `[[`, "results")))
}
stanimal_reml <- lapply(reps, function(r) readRDS(rep_file(r, "stanimal_reml")))
cat("stanimal REML converged in",
    sum(vapply(stanimal_reml, `[[`, TRUE, "converged")), "of",
    length(stanimal_reml), "replicates, with a singular G in",
    sum(vapply(stanimal_reml, `[[`, 1, "eigen_ratio") < 1e-6), "\n")
rows <- rbind(rows, do.call(rbind, lapply(stanimal_reml, `[[`, "results")))
rows$ess_per_s <- rows$min_ess / rows$time_s
stan_rate <- setNames(rows$ess_per_s[rows$engine == "stanimal"],
                      rows$rep[rows$engine == "stanimal"])
rows$stanimal_speedup <- stan_rate[as.character(rows$rep)] / rows$ess_per_s
rownames(rows) <- NULL
write.csv(rows[order(rows$rep, rows$engine), ],
          file.path(results_dir, "package_comparison_replicates.csv"),
          row.names = FALSE)

# A replicate whose brms fit returned non-finite correlation draws has no brms
# estimate (NA in the table); replicates cached before the finite-draw check
# recorded NaN for the overshoot, which says the same.
brms_overshoot <- vapply(cached, function(x)
  x$extra$brms_cor_overshoot %||% NA_real_, numeric(1))
brms_bad <- reps[is.nan(brms_overshoot) |
                   vapply(cached, function(x)
                     (x$extra$brms_cor_nonfinite %||% 0) > 0, logical(1))]
cat(sprintf("brms: non-finite correlation draws in replicates %s\n",
            if (length(brms_bad)) paste(brms_bad, collapse = ", ") else "none"))
finite_overshoot <- brms_overshoot[is.finite(brms_overshoot)]
cat(sprintf("brms correlation draws beyond +-1, largest overshoot %s\n",
            if (length(finite_overshoot)) format(max(finite_overshoot),
                                                 digits = 3) else
              "not recorded (replicates cached before the check)"))
bglr_order <- vapply(cached, function(x)
  x$extra$bglr_order_error %||% NA_real_, numeric(1))
cat(sprintf("BGLR sample file vs reported Omega, largest max abs difference over replicates %.3g\n",
            max(bglr_order, na.rm = TRUE)))

engines <- c("stanimal", "brms", "MCMCglmm", "BGLR", "stanimal_reml", "sommer",
             "asreml", "wombat")
engines <- engines[engines %in% rows$engine]
summary_table <- do.call(rbind, lapply(engines, function(e) {
  d <- rows[rows$engine == e, ]
  # failed: replicates with no estimate of G, left out of the accuracy medians
  out <- data.frame(engine = e, reps = nrow(d),
                    failed = sum(is.na(d$G_relative_mse)))
  for (v in c("G_relative_mse", "E_relative_mse", "h2_relative_mse",
              "corrG_relative_mse", "min_ess", "ess_ratio", "time_s",
              "ess_per_s", "stanimal_speedup")) {
    x <- d[[v]]
    if (all(is.na(x))) {
      out[paste0(v, c("_median", "_min", "_max"))] <- NA_real_
    } else {
      out[[paste0(v, "_median")]] <- stats::median(x, na.rm = TRUE)
      out[[paste0(v, "_min")]] <- min(x, na.rm = TRUE)
      out[[paste0(v, "_max")]] <- max(x, na.rm = TRUE)
    }
  }
  out$divergences <- if (all(is.na(d$divergences))) NA_real_ else
    sum(d$divergences, na.rm = TRUE)
  out
}))
write.csv(summary_table, file.path(results_dir, "package_comparison.csv"),
          row.names = FALSE)

ver <- function(p) tryCatch(as.character(packageVersion(p)),
                             error = function(e) NA_character_)
# Sampled fits read from the cache keep the version recorded when they were run.
meta_file <- file.path(results_dir, "package_comparison_meta.csv")
sampled_with <- if (length(pending) || !file.exists(meta_file))
  ver("stanimal") else read.csv(meta_file)$stanimal
meta <- data.frame(
  stanimal = sampled_with,
  stanimal_reml = paste(unique(vapply(stanimal_reml, `[[`, "", "version")),
                        collapse = ", "),
  cmdstan = cmdstanr::cmdstan_version(),
  brms = ver("brms"), MCMCglmm = ver("MCMCglmm"), BGLR = ver("BGLR"),
  sommer = ver("sommer"), asreml = ver("asreml"),
  # the build date in the program's own banner
  wombat = if (has_wombat) sub(".*WOMBAT +([0-9-]+).*", "\\1", grep(
    "WOMBAT +[0-9]{2}-[0-9]{2}-[0-9]{4}", suppressWarnings(system2(
      wombat_binary, c("--batch", "none.par"), stdout = TRUE, stderr = TRUE)),
    value = TRUE)[1]) else NA_character_,
  R = as.character(getRversion()), host = Sys.info()[["nodename"]],
  n_traits = n_traits, n_individuals = simulate_replicate(1L)$n,
  chains = n_chains, reps = n_reps, parallel = parallel,
  seed = paste("pedigree 1234 + rep - 1; truth 4321; data 20261400 + rep",
               "(rep 1 continues the 4321 stream); samplers 20261109-20261111",
               "+ 1000 (rep - 1)"))
write.csv(meta, meta_file, row.names = FALSE)

cat("\n", n_traits, " traits, ", meta$n_individuals, " individuals, ",
    n_reps, " replicates: median [min, max]\n", sep = "")
show <- function(v, digits = 3)
  sprintf(paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]"),
          summary_table[[paste0(v, "_median")]],
          summary_table[[paste0(v, "_min")]],
          summary_table[[paste0(v, "_max")]])
print(data.frame(engine = summary_table$engine,
                 failed = summary_table$failed,
                 G = show("G_relative_mse"), corrG = show("corrG_relative_mse"),
                 h2 = show("h2_relative_mse"), time_s = show("time_s", 1),
                 ess_per_s = show("ess_per_s", 1),
                 speedup = show("stanimal_speedup", 1),
                 divergences = summary_table$divergences),
      row.names = FALSE)
cat("\nWrote R/results/package_comparison{,_replicates,_meta}.csv\n")

# The LKJ prior on the traits against the default, by number of traits
#
# Traits with every genetic correlation equal to sqrt(0.6) = 0.77, 600 individuals
# in a five-generation pedigree, 2, 3, 4, 6, 8 and 12 traits, 20 replicates. Each
# fit runs two chains of 750 iterations after 750 of warm-up on one core.
# --design shared (default) gives E the correlations of G, which favors the default,
# and --design G_only draws E from an LKJ(2) distribution, with no size axis.
#
# Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1:
#   Rscript R/prior_basis_few_traits.R --reps 20 --parallel 100
# Needs stanimal 0.10.0. Writes prior_basis_few_traits.csv to R/results/, or to
# R/results/size_in_G_only/ for --design G_only, unless --out names another folder.

suppressMessages(library(stanimal))
stopifnot(utils::packageVersion("stanimal") >= "0.10.0")
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1L]
}
reps     <- as.integer(arg_value("--reps", 20L))
parallel <- as.integer(arg_value("--parallel", 4L))
design   <- match.arg(arg_value("--design", "shared"), c("shared", "G_only"))
out_dir  <- arg_value("--out", if (design == "shared") "R/results" else "R/results/size_in_G_only")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
traits   <- as.integer(strsplit(arg_value("--traits", "2,3,4,6,8,12"), ",")[[1]])
integration <- 0.6

simulate_traits <- function(K, rep) {
  set.seed(1000 * K + rep)
  n_gen <- 5; n_breed <- 120
  ped <- data.frame(id = 1:(n_gen * n_breed), sire = NA_integer_, dam = NA_integer_,
                    sex = sample(c("M", "F"), n_gen * n_breed, TRUE))
  for (g in 2:n_gen) {
    kids <- ((g - 1) * n_breed + 1):(g * n_breed)
    pool <- ped[ped$id < min(kids), ]
    ped$sire[kids] <- sample(pool$id[pool$sex == "M"], n_breed, TRUE)
    ped$dam[kids]  <- sample(pool$id[pool$sex == "F"], n_breed, TRUE)
  }
  A <- makeA(ped); n <- nrow(A)
  R <- matrix(sqrt(integration), K, K); diag(R) <- 1
  s_G <- sqrt(runif(K, 0.25, 0.6)); s_E <- sqrt(runif(K, 0.6, 1))
  G <- R * (s_G %o% s_G)
  E <- if (design == "shared") R * (s_E %o% s_E) else
    random_covariance(K, variances = s_E^2, method = "lkj", lkj_prior = 2)
  Y <- 10 + t(chol(A)) %*% matrix(rnorm(n * K), n) %*% chol(G) +
    matrix(rnorm(n * K), n) %*% chol(E)
  list(Y = Y, A = A, G = G, E = E)
}

run_task <- function(t) {
  s <- simulate_traits(t$K, t$rep)
  upper <- upper.tri(s$G)
  fit <- suppressWarnings(lmm_animal(s$Y, A = s$A, prior_basis = t$basis, iter = 1500,
                                     warmup = 750, chains = 2, cores = 1, refresh = 0,
                                     seed = t$rep, show_messages = FALSE))
  G <- draws_mean(fit, "G"); E <- draws_mean(fit, "E")
  data.frame(t, G_mse = mean((G - s$G)^2) / mean(s$G^2),
             h2_true = mean(diag(s$G) / diag(s$G + s$E)), h2 = mean(diag(G) / diag(G + E)),
             r_true = mean(cov2cor(s$G)[upper]), r = mean(draws_mean(fit, "corrG")[upper]),
             rhat = max(fit$summary("G", "rhat")$rhat),
             div = sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent))
}

tasks <- expand.grid(K = traits, rep = seq_len(reps), basis = c("phenotypic", "traits"),
                     stringsAsFactors = FALSE)
# compile both programs before forking
for (b in c("phenotypic", "traits")) invisible(run_task(list(K = 2L, rep = 0L, basis = b)))
tasks <- tasks[order(-tasks$K), ]
rows <- parallel::mclapply(seq_len(nrow(tasks)), function(i)
  tryCatch(run_task(as.list(tasks[i, ])), error = conditionMessage),
  mc.cores = parallel, mc.preschedule = FALSE)
failed <- Filter(is.character, rows)
if (length(failed)) cat("Failed fits:", unlist(failed), sep = "\n")
rows <- do.call(rbind, Filter(is.data.frame, rows))
write.csv(rows, file.path(out_dir, "prior_basis_few_traits.csv"), row.names = FALSE)
print(aggregate(cbind(G_mse, h2_true, h2, r_true, r, rhat, div) ~ basis + K, rows, median))

# Simulation shared by R/recovery.R and R/recovery_replicates.R
#
# The two recovery truths and the simulation of one replicate. Scenario A is a
# fixed three-factor G with overlapping factors; Scenario B draws an
# unstructured G per replicate. simulate_replicate(scenario, rep) is
# deterministic in its two arguments for a given RNGkind(). The workers of
# R/recovery_replicates.R use L'Ecuyer-CMRG and R/recovery.R uses R's default, so
# the data set of R/recovery.R is not replicate 1 of that study.
#
# Needs library(stanimal) to be attached.

n_traits <- 12L
traits <- sprintf("t%02d", seq_len(n_traits))

## Truths ----------------------------------------------------------------------

# Scenario A: fixed across replicates.
Lambda_A <- matrix(0, n_traits, 3)
Lambda_A[1:6, 1]  <- c(0.75, 0.70, 0.65, 0.60, 0.50, 0.40)
Lambda_A[4:9, 2]  <- c(0.45, -0.55, 0.65, 0.70, 0.60, -0.50)
Lambda_A[c(7:12, 1:2), 3] <- c(0.30, 0.35, 0.45, 0.50, 0.45, 0.40, -0.30, 0.25)
psi_A <- c(0.30, 0.25, 0.40, 0.20, 0.35, 0.45, 0.30, 0.25, 0.50, 0.40, 0.55,
           0.60)
G_A <- Lambda_A %*% t(Lambda_A) + diag(psi_A)
dimnames(G_A) <- list(traits, traits)

# Scenario B: a partial-correlation G, redrawn until well enough conditioned.
draw_G_B <- function(bound = 1e4) {
  tries <- 0L
  repeat {
    tries <- tries + 1L
    G <- random_covariance(n_traits, min_var = 0.25, max_var = 0.6,
                           method = "partial", trait_names = traits)
    ev <- eigen(stats::cov2cor(G), symmetric = TRUE, only.values = TRUE)$values
    if (max(ev) / min(ev) < bound)
      return(structure(G, tries = tries, condition = max(ev) / min(ev)))
  }
}

## Simulation of one replicate --------------------------------------------------
# Deterministic in (scenario, replicate) for a given RNGkind(), so a fit can rebuild its data in a
# forked worker without anything being passed but the two labels.

simulate_replicate <- function(scenario, rep) {
  seed <- switch(scenario, A = 20261200L, B = 20261300L) + rep
  set.seed(seed)
  n_gen <- 5L; n_breed <- 120L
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
  G <- if (scenario == "A") G_A else draw_G_B()
  E <- random_covariance(n_traits, min_var = 0.6, max_var = 1.0,
                         method = "lkj", lkj_prior = 2, trait_names = traits)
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

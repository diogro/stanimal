# prior_basis: the scale and LKJ priors applied on rotated axes, with the
# likelihood left on the traits (animalModelGH2Basis.stan and its variants).

test_that("prior_basis is validated before anything is compiled", {
  sim <- simulate_animal(n_fam = 8, size = 4, G = G3, E = E3, seed = 31)
  call <- function(...) lmm_animal(sim$Y, sim$X, sim$A, ...)
  expect_error(call(prior_basis = "other"), "should be one of")
  expect_error(call(prior_basis = diag(2)), "3 by 3 matrix")
  expect_error(call(prior_basis = matrix(1, 3, 3)), "invertible")
  expect_error(call(prior_basis = "phenotypic", correlation_prior = "size"),
               "cannot be combined with `correlation_prior")
  expect_error(suppressWarnings(call(prior_basis = "phenotypic",
                                     genetic_structure = "factor",
                                     n_factors = 1)),
               "unstructured `G` and `E`")
  expect_error(lmm_animal(sim$Y[, 1], sim$X, sim$A, prior_basis = "phenotypic"),
               "at least two traits")
})

test_that("the phenotypic basis whitens the residual phenotypic covariance", {
  sim <- simulate_animal(n_fam = 30, size = 8, G = G3, E = E3, seed = 32)
  YX <- stanimal:::.check_response_design(sim$Y, sim$X, allow_na = TRUE,
                                          allow_empty_rows = TRUE)
  basis <- stanimal:::.check_prior_basis("phenotypic", YX$Y, YX$X, YX$missing,
                                         "unstructured", "unstructured", "lkj",
                                         NULL)
  Ys <- sweep(YX$Y, 2, apply(YX$Y, 2, stats::sd), "/")
  P <- stats::cov(stats::lm.fit(YX$X, Ys)$residuals)
  expect_equal(basis %*% t(basis), unname(P), tolerance = 1e-8)
  expect_null(stanimal:::.check_prior_basis("traits", YX$Y, YX$X, YX$missing,
                                            "unstructured", "unstructured",
                                            "lkj", NULL))
})

skip_if_no_cmdstan()

basis_fit <- function(sim, ..., Y = sim$Y) {
  suppressWarnings(lmm_animal(Y, sim$X, sim$A,
                              iter = 300, warmup = 150, chains = 2, cores = 2,
                              seed = 3, refresh = 0, show_messages = FALSE,
                              ...))
}

test_that("the rotated basis is the default of the unstructured LKJ model only", {
  sim <- simulate_animal(n_fam = 12, size = 5, G = G3, E = E3, seed = 33)
  default <- basis_fit(sim)
  expect_equal(dim(attr(default, "prior_basis")), c(3L, 3L))
  expect_true(all(c("h2_common", "tau_h2", "h2_basis") %in%
                    default$metadata()$stan_variables))
  named <- basis_fit(sim, prior_basis = "phenotypic")
  expect_equal(attr(named, "prior_basis"), attr(default, "prior_basis"))
  traits <- basis_fit(sim, prior_basis = "traits")
  expect_null(attr(traits, "prior_basis"))
  expect_false("h2_common" %in% traits$metadata()$stan_variables)
  # models the basis is not defined for keep their priors on the traits
  expect_null(attr(basis_fit(sim, correlation_prior = "size"), "prior_basis"))
  expect_null(attr(basis_fit(sim, residual_structure = "diagonal"),
                   "prior_basis"))
  expect_null(attr(basis_fit(sim, Y = sim$Y[, 1]), "prior_basis"))
  rotated <- basis_fit(sim, prior_basis = diag(3))
  expect_equal(attr(rotated, "prior_basis"), diag(3))
})

test_that("prior draws of a rotated basis follow the pooled model", {
  set.seed(4)
  basis <- matrix(stats::rnorm(9), 3) + 2 * diag(3)
  d <- animal_prior_draws(3, n = 500, prior_basis = basis)
  expect_equal(nrow(d), 500L * 6L)
  h2 <- d$value[d$type == "Heritability"]
  expect_true(all(h2 > 0 & h2 < 1))
  expect_true(all(abs(d$value[d$type == "Genetic correlation"]) <= 1))
  expect_error(animal_prior_draws(3, prior_basis = diag(2)), "3 by 3 matrix")
  expect_error(animal_prior_draws(3, prior_basis = diag(3),
                                  correlation_prior = "size"),
               "cannot be combined")
})

test_that("a rotated basis keeps the likelihood of the traits", {
  sim <- simulate_animal(n_fam = 12, size = 5, G = G3, E = E3, seed = 34)
  set.seed(1)
  basis <- matrix(stats::rnorm(9), 3) + 2 * diag(3)
  fit <- basis_fit(sim, prior_basis = basis)
  d <- fit$draws(c("G", "E", "beta", "log_lik"), format = "draws_matrix")
  eig <- eigen(sim$A, symmetric = TRUE)
  Yr <- crossprod(eig$vectors, sim$Y)
  Xr <- crossprod(eig$vectors, sim$X)
  ij <- sprintf("[%d,%d]", rep(1:3, 3), rep(1:3, each = 3))
  for (r in c(1, 100)) {
    G <- matrix(d[r, paste0("G", ij)], 3)
    E <- matrix(d[r, paste0("E", ij)], 3)
    B <- matrix(d[r, grep("^beta\\[", colnames(d))], 3)
    res <- Yr - Xr %*% t(B)
    ll <- sum(vapply(seq_len(nrow(res)), function(n) {
      S <- eig$values[n] * G + E
      -0.5 * (3 * log(2 * pi) + as.numeric(determinant(S)$modulus) +
                drop(res[n, ] %*% solve(S, res[n, ])))
    }, numeric(1)))
    # Stan's log_lik is for the standardized traits
    constant <- nrow(sim$Y) * sum(log(apply(sim$Y, 2, stats::sd)))
    expect_equal(sum(d[r, grep("^log_lik", colnames(d))]) - constant, ll,
                 tolerance = 1e-4)
  }
})

test_that("the phenotypic basis runs with incomplete records", {
  sim <- simulate_animal(n_fam = 12, size = 5, G = G3, E = E3, seed = 35)
  Y <- sim$Y
  Y[c(2, 9, 17), 1] <- NA
  Y[c(4, 9), 3] <- NA
  fit <- basis_fit(sim, Y = Y, prior_basis = "phenotypic")
  expect_equal(dim(attr(fit, "prior_basis")), c(3L, 3L))
  h2 <- fit$summary("h2", "mean")$mean
  expect_true(all(h2 > 0 & h2 < 1))
  expect_equal(nrow(fit$summary("Y_mis")), 5L)
})

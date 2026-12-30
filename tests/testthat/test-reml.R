# The REML fit against dense algebra on the scale of the data, so these tests
# need no other package.

# Restricted log-likelihood and GLS fixed effects of the observed records.
dense_reml <- function(Y, X, A, G, E) {
  y <- c(Y)
  seen <- !is.na(y)
  V <- (kronecker(G, A) + kronecker(E, diag(nrow(Y))))[seen, seen]
  D <- kronecker(diag(ncol(Y)), X)[seen, , drop = FALSE]
  Vi <- solve(V)
  XVX <- crossprod(D, Vi %*% D)
  # the scales of the traits and covariates are far apart: solve on a common one
  size <- 1 / sqrt(diag(XVX))
  beta <- size * solve(XVX * tcrossprod(size),
                       size * crossprod(D, Vi %*% y[seen]))
  r <- y[seen] - D %*% beta
  log_det <- function(M) as.numeric(determinant(M)$modulus)
  list(loglik = -0.5 * (log_det(V) + log_det(XVX) +
                          drop(crossprod(r, Vi %*% r)) +
                          (sum(seen) - ncol(D)) * log(2 * pi)),
       beta = t(matrix(beta, ncol(X))))
}

# traits on very different scales, and a covariate far from zero
reml_data <- function(n_fam = 30, size = 5, gaps = 0, seed = 21) {
  sim <- simulate_animal(n_fam = n_fam, size = size, G = G3, E = E3,
                         seed = seed)
  sim$Y <- sweep(sim$Y, 2, c(1, 100, 0.01), "*")
  sim$X[, "x"] <- sim$X[, "x"] + 1000
  if (gaps) sim$Y[sample(length(sim$Y), gaps)] <- NA
  colnames(sim$Y) <- c("a", "b", "c")
  sim
}

test_that("likelihood and fixed effects match dense algebra at the maximum", {
  for (gaps in c(0, 40)) {
    sim <- reml_data(gaps = gaps)
    if (gaps) sim$Y[7, ] <- NA                    # an individual with no record
    fit <- lmm_animal_reml(sim$Y, sim$X, sim$A)
    expect_true(fit$converged)
    dense <- dense_reml(sim$Y, sim$X, sim$A, fit$G, fit$E)
    expect_equal(fit$loglik, dense$loglik, tolerance = 1e-8)
    expect_equal(fit$beta, dense$beta, tolerance = 1e-6, ignore_attr = TRUE)
    # no nearby pair of covariances does better
    set.seed(3)
    wiggle <- function(m) {
      L <- t(chol(m))
      tcrossprod(L * (1 + 0.05 * matrix(rnorm(9), 3)))
    }
    others <- replicate(15, dense_reml(sim$Y, sim$X, sim$A, wiggle(fit$G),
                                       wiggle(fit$E))$loglik)
    expect_lt(max(others), fit$loglik)
  }
})

test_that("a balanced one-way layout gives the ANOVA estimates", {
  # clones: a singular A, and REML has a closed form
  set.seed(6)
  A <- kronecker(diag(40), matrix(1, 3, 3))
  family <- rep(1:40, each = 3)
  G <- matrix(c(1, 0.4, 0.4, 1), 2)
  Y <- rmvn(40, G)[family, ] + rmvn(120, diag(0.5, 2))
  fit <- lmm_animal_reml(Y, A = A)
  means <- rowsum(Y, family) / 3
  within <- crossprod(Y - means[family, ]) / 80
  expect_equal(fit$E, within, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(fit$G, cov(means) - within / 3, tolerance = 1e-4,
               ignore_attr = TRUE)
  expect_equal(fit$beta[, 1], colMeans(Y), ignore_attr = TRUE)
})

test_that("estimates, standard errors and likelihood follow the units of Y", {
  sim <- reml_data(gaps = 10)
  fit <- lmm_animal_reml(sim$Y, sim$X, sim$A)
  s <- c(10, 0.1, 3)
  scaled <- lmm_animal_reml(sweep(sim$Y, 2, s, "*"), sim$X, sim$A)
  expect_equal(scaled$G, fit$G * tcrossprod(s), tolerance = 1e-5)
  expect_equal(scaled$G_se, fit$G_se * tcrossprod(s), tolerance = 1e-5)
  expect_equal(scaled$beta, fit$beta * s, tolerance = 1e-5)
  expect_equal(scaled$h2, fit$h2, tolerance = 1e-5)
  expect_equal(unname(fit$G_se[cbind(c(1, 2, 2), c(1, 1, 2))]),
               unname(sqrt(diag(fit$G_vcov))[1:3]))
})

test_that("the result is named, printed, and refused by draw functions", {
  sim <- reml_data()
  fit <- lmm_animal_reml(sim$Y, sim$X, sim$A)
  expect_s3_class(fit, "stanimal_reml")
  expect_equal(dimnames(fit$G), list(c("a", "b", "c"), c("a", "b", "c")))
  expect_equal(dimnames(fit$beta), list(c("a", "b", "c"), c("Int", "x", "z")))
  expect_equal(fit$P, fit$G + fit$E)
  expect_equal(fit$h2, diag(fit$G) / diag(fit$P))
  expect_equal(fit$corrG, cov2cor(fit$G))
  expect_output(print(fit), "REML animal model: 3 trait")
  expect_error(fit_draws(fit), "point estimates")
  expect_error(draws_mean(fit, "G"), "point estimates")
})

test_that("one trait as a vector, eigen_A and row names work", {
  sim <- reml_data()
  one <- lmm_animal_reml(sim$Y[, 1], sim$X, sim$A)
  expect_equal(dim(one$G), c(1L, 1L))
  expect_equal(dim(one$beta), c(1L, 3L))

  ids <- paste0("id", seq_len(nrow(sim$Y)))
  dimnames(sim$A) <- list(ids, ids)
  rownames(sim$Y) <- ids
  fit <- lmm_animal_reml(sim$Y, sim$X, sim$A)
  set.seed(2)
  shuffled <- sample(ids)
  A <- sim$A[shuffled, shuffled]
  e <- eigen(A, symmetric = TRUE)
  again <- lmm_animal_reml(sim$Y, sim$X, A,
                           eigen_A = list(Q = e$vectors, lambda = e$values))
  expect_equal(again$G, fit$G, tolerance = 1e-5)
})

test_that("a trait without genetic variance gets a zero, not an error", {
  # full sibs less alike than unrelated individuals
  set.seed(4)
  A <- make_A(40, 4)
  Y <- matrix(rnorm(320), 160)
  family <- rep(1:40, each = 4)
  Y[, 1] <- Y[, 1] - (rowsum(Y[, 1], family) / 4)[family]
  fit <- lmm_animal_reml(Y, A = A)
  expect_true(fit$converged)
  expect_lt(fit$h2[[1]], 1e-6)
  expect_true(is.na(fit$corrG[1, 2]))
})

test_that("models that are not identified are refused", {
  sim <- reml_data()
  n <- nrow(sim$Y)
  expect_error(lmm_animal_reml(sim$Y, sim$X, diag(n)), "identity")
  apart <- sim$Y
  apart[1:75, 1] <- NA
  apart[76:150, 2] <- NA
  expect_error(lmm_animal_reml(apart, sim$X, sim$A), "every pair")
  partial <- sim$Y
  partial[sim$X[, "z"] == 1, 2] <- NA
  expect_error(lmm_animal_reml(partial, sim$X, sim$A), "rank deficient.* b")
  exact <- sim$Y
  exact[, 2] <- sim$X %*% c(1, 2, 3)
  expect_error(lmm_animal_reml(exact, sim$X, sim$A), "no residual variation")
  expect_error(lmm_animal_reml(sim$Y, sim$X, sim$A, max_iter = 0), "max_iter")
  expect_warning(lmm_animal_reml(sim$Y, sim$X, sim$A, max_iter = 1),
                 "did not converge")
})

test_that("breeding values are the BLUPs of the mixed model equations", {
  for (gaps in c(0, 40)) {
    sim <- reml_data(gaps = gaps)
    if (gaps) sim$Y[7, ] <- NA                    # predicted from its relatives
    fit <- lmm_animal_reml(sim$Y, sim$X, sim$A)
    ebv <- breeding_values(fit)
    n <- nrow(sim$Y)
    y <- c(sim$Y)
    seen <- !is.na(y)
    # Henderson's equations for the observed records; their inverse holds the
    # prediction error variances. An orthonormal X changes neither.
    W <- cbind(kronecker(diag(3), qr.Q(qr(sim$X))), diag(3 * n))[seen, ]
    R_inv <- solve(kronecker(fit$E, diag(n))[seen, seen])
    C <- crossprod(W, R_inv %*% W)
    u <- 9 + seq_len(3 * n)
    C[u, u] <- C[u, u] + kronecker(solve(fit$G), solve(sim$A))
    size <- 1 / sqrt(diag(C))
    C_inv <- solve(C * tcrossprod(size)) * tcrossprod(size)
    solution <- C_inv %*% crossprod(W, R_inv %*% y[seen])
    expect_equal(unname(ebv$values), matrix(solution[u], n), tolerance = 1e-6)
    pev <- matrix(diag(C_inv)[u], n)
    expect_equal(unname(ebv$se), sqrt(pev), tolerance = 1e-6)
    expect_equal(unname(ebv$reliability),
                 1 - pev / outer(diag(sim$A), unname(diag(fit$G))),
                 tolerance = 1e-6)
  }
  expect_output(print(ebv), "REML estimates")
  expect_null(breeding_values(fit, se = FALSE)$se)
  expect_equal(colnames(ebv$values), c("a", "b", "c"))
})

test_that("a trait without genetic variance has predictions of zero", {
  set.seed(4)
  Y <- matrix(rnorm(320), 160)
  family <- rep(1:40, each = 4)
  Y[, 1] <- Y[, 1] - (rowsum(Y[, 1], family) / 4)[family]
  Y[, 2] <- Y[, 2] + rnorm(40)[family]
  ebv <- breeding_values(lmm_animal_reml(Y, A = make_A(40, 4)))
  expect_lt(max(abs(ebv$values[, 1])), 1e-4)
  expect_true(all(is.na(ebv$reliability[, 1])))
  expect_false(anyNA(ebv$reliability[, 2]))
})

test_that("functions that need draws still refuse a REML fit", {
  sim <- reml_data(gaps = 5)
  fit <- lmm_animal_reml(sim$Y, sim$X, sim$A)
  expect_error(imputed_data(fit), "point estimates")
  expect_error(posterior_predictive(fit), "point estimates")
  expect_error(fit_loo(fit), "point estimates")
})

# REML fit of the animal model, with the solver of the indri package.
#
# With A = Q diag(lambda) Q' the rotated records Q'Y have independent rows,
#   y*_i ~ N(B' x*_i, lambda_i G + E),
# and a T with T E T' = I and T G T' = diag(d) makes the traits independent
# too, so the likelihood of complete data costs O(N K) after one
# eigendecomposition. Each gap in Y is given a fixed effect of its own, which
# makes the restricted likelihood exactly that of the observed records,
# whatever value stands in the gap.
#
# src/reml.cpp maximises that likelihood; it is indri's file, unchanged. This
# file prepares its input, puts the estimates back on the scale of Y, and adds
# the fixed effects.

# E is estimated as L L' + floor * I, so that it can be factorised when the
# REML estimate is singular. The solver sees traits of unit residual variance.
.reml_floor <- 1e-6

#' Fit an animal model by REML
#'
#' Estimates the genetic and residual covariance matrices of a univariate or
#' multivariate animal model by restricted maximum likelihood, with the
#' compiled solver of the \pkg{indri} package. It has no priors and returns
#' point estimates, usually in well under a second for a few traits. Use it to
#' compare \code{\link{lmm_animal}} with a REML analysis of the same model, or
#' for a quick first look at the data.
#'
#' @param Y Numeric response vector or matrix, with individuals in rows.
#'   \code{NA} marks a missing record; every observed record is used.
#' @param X Optional numeric full-column-rank fixed-effects design matrix, with
#'   the same rows as \code{Y}. The default \code{NULL} fits an intercept-only
#'   model. It needs no column representing a constant.
#' @param A Symmetric positive-semidefinite relationship matrix, matched to
#'   \code{Y} as in \code{\link{lmm_animal}}.
#' @param eigen_A Optional eigendecomposition of \code{A}, as in
#'   \code{\link{lmm_animal}}. The decomposition is most of the cost of a fit
#'   with few traits, so supply it when fitting many models on the same
#'   \code{A}.
#' @param max_iter Largest number of iterations of the optimizer, a whole
#'   number.
#' @return An object of class \code{stanimal_reml}, a list with
#'   \itemize{
#'     \item \code{G}, \code{E}, \code{P} the genetic, residual and phenotypic
#'       (\code{G + E}) covariance matrices, on the scale of \code{Y}.
#'     \item \code{corrG} the genetic correlations, \code{NA} for a trait whose
#'       genetic variance is estimated as zero.
#'     \item \code{h2} the heritability of each trait.
#'     \item \code{beta} the generalized least squares estimates of the fixed
#'       effects at the estimated covariances, trait by term.
#'     \item \code{G_se} the approximate standard errors of the entries of
#'       \code{G}, and \code{G_vcov} the sampling covariance of its lower
#'       triangle, taken row by row. Both come from the inverse average
#'       information, and are \code{NULL} when that matrix is singular.
#'     \item \code{loglik} the maximized restricted log-likelihood.
#'     \item \code{converged}, \code{iterations} whether the optimizer
#'       certified the maximum, and how many steps it took.
#'     \item \code{elapsed} seconds the fit took, with the decomposition of
#'       \code{A}.
#'     \item \code{call} the matched call.
#'   }
#'   \code{\link{breeding_values}} predicts the breeding values from it. There
#'   are no draws, so \code{\link{fit_draws}} and the other functions that read
#'   a posterior refuse it.
#' @details The model is the one of \code{\link{lmm_animal}} with unstructured
#'   \code{G} and \code{E}, without its priors. Both matrices are kept positive
#'   semidefinite, so with weak data the estimate of \code{G} can be singular,
#'   with genetic correlations at or near -1 and 1 or variances of zero. The
#'   standard errors rely on large samples and are not reliable there.
#'
#'   Every missing record adds a column to the equations the solver factorizes,
#'   so gaps cost time: with five traits in 500 individuals, 1000 missing
#'   records out of 2500 took the fit from 0.01 to 1.4 seconds. Two traits
#'   never observed in the same individual are refused, since their residual
#'   covariance is not identified.
#'
#'   Restricted log-likelihoods can be compared only between fits with the same
#'   \code{Y} and \code{X}. Programs differ in the constants they drop from it.
#' @seealso \code{\link{lmm_animal}}, \code{\link{lmm_animal_gibbs}},
#'   \code{\link{breeding_values}}
#' @examples
#' set.seed(1)
#' A <- kronecker(diag(40), matrix(0.5, 5, 5) + diag(0.5, 5))
#' G <- matrix(c(1, 0.5, 0.5, 1), 2)
#' Y <- t(chol(A)) %*% matrix(rnorm(400), 200) %*% chol(G) +
#'   matrix(rnorm(400), 200)
#' colnames(Y) <- c("wing", "tail")
#' fit <- lmm_animal_reml(Y, A = A)
#' fit
#' fit$G_se
#' breeding_values(fit)
#' @useDynLib stanimal, .registration = TRUE, .fixes = "C_"
#' @export
lmm_animal_reml <- function(Y, X = NULL, A, eigen_A = NULL, max_iter = 200) {
  call <- match.call()
  started <- proc.time()[["elapsed"]]
  max_iter <- .check_whole(max_iter, "max_iter")
  # No mean is shifted through the design here, so X needs no constant column.
  YX <- .check_response_design(Y, X, require_constant = FALSE,
                               allow_na = TRUE, allow_empty_rows = TRUE)
  relationship <- .animal_relationship(A, YX$Y, eigen_A = eigen_A)
  data <- .reml_data(YX$Y, YX$X, YX$missing$miss == 0L, relationship)

  k <- ncol(YX$Y)
  fit <- .Call(C_indri_reml_fit, data$solver, data$start, c(FALSE, FALSE),
               data$residual, max_iter, 1e-9)
  if (!fit$converged)
    warning("REML did not converge in ", fit$iterations, " iterations; the ",
            "estimates are not certified as a maximum. Try a larger ",
            "`max_iter` or fewer traits.", call. = FALSE)

  # back from unit residual variances and an orthonormal design
  y_names <- colnames(YX$Y) %||% paste0("trait", seq_len(k))
  x_names <- colnames(YX$X) %||% paste0("x", seq_len(ncol(YX$X)))
  scales <- tcrossprod(data$y_scale)
  square <- function(m) {
    dimnames(m) <- list(y_names, y_names)
    m
  }
  G <- square(fit$cov[[1L]] * scales)
  E <- square(fit$cov[[2L]] * scales)
  fixed <- .reml_fixed(data$solver, fit$cov[[1L]], fit$cov[[2L]])
  beta <- t(backsolve(data$x_root, fixed$beta)) * data$y_scale
  dimnames(beta) <- list(y_names, x_names)

  G_se <- G_vcov <- NULL
  if (!is.null(fit$vcov)) {
    index <- .lower_index(k)
    entry_scale <- scales[index]
    G_vcov <- fit$vcov * tcrossprod(entry_scale)
    entries <- sprintf("G[%s,%s]", y_names[index[, 1L]], y_names[index[, 2L]])
    dimnames(G_vcov) <- list(entries, entries)
    G_se <- matrix(0, k, k)
    G_se[index] <- G_se[index[, 2:1, drop = FALSE]] <- sqrt(diag(G_vcov))
    G_se <- square(G_se)
  }

  df <- data$n_observed - ncol(YX$X)
  loglik <- -fit$value - 0.5 * sum(df) * log(2 * pi) -
    sum(df * log(data$y_scale)) - k * sum(log(abs(diag(data$x_root))))

  # The zero standing in each gap, less its estimated effect, is the expected
  # record given the observed ones; breeding_values() predicts from these.
  Y_completed <- YX$Y
  gaps <- YX$missing$miss == 1L
  Y_completed[gaps] <- (-fixed$gaps * data$y_scale[data$solver$gap_trait])

  # A variance this small is zero to the optimizer, and its correlations noise.
  sd_G <- sqrt(diag(G))
  sd_G[diag(fit$cov[[1L]]) < 1e-8] <- NA
  structure(
    list(G = G, E = E, P = G + E,
         corrG = square(G / tcrossprod(sd_G)),
         h2 = stats::setNames(diag(G) / diag(G + E), y_names),
         beta = beta, G_se = G_se, G_vcov = G_vcov, loglik = loglik,
         converged = fit$converged, iterations = fit$iterations,
         elapsed = proc.time()[["elapsed"]] - started, call = call),
    class = "stanimal_reml",
    stanimal_data = list(family = "animal", Y = YX$Y_raw, X = YX$X,
                         A = relationship$A, Y_completed = Y_completed))
}

#' @export
print.stanimal_reml <- function(x, digits = 3, ...) {
  cat("REML animal model: ", nrow(x$G), " trait(s), ",
      if (x$converged) "converged" else "NOT converged", " in ", x$iterations,
      " iterations\n", sep = "")
  cat("Restricted log-likelihood:", format(x$loglik, nsmall = 2), "\n")
  cat("\nG:\n")
  print(round(x$G, digits), ...)
  cat("\nE:\n")
  print(round(x$E, digits), ...)
  cat("\nh2:\n")
  print(round(x$h2, digits), ...)
  invisible(x)
}

# Row and column of the lower-triangle entries of a k x k matrix, row by row.
.lower_index <- function(k)
  cbind(rep(seq_len(k), seq_len(k)), sequence(seq_len(k)))

# The input of the solver: rotated data in units of the residual standard
# deviations, starting covariances, and what is needed to undo the scaling.
# `seen` marks the observed entries of Y, which holds zeros elsewhere.
.reml_data <- function(Y, X, seen, relationship) {
  Q <- relationship$Q
  lambda <- relationship$lambda
  labels <- .trait_labels(Y)
  Y <- unname(Y)
  storage.mode(Y) <- "double"
  n <- nrow(Y)
  k <- ncol(Y)
  if (max(lambda) - min(lambda) <= .eigen_tolerance(lambda))
    stop("`A` is proportional to the identity, so genetic and residual ",
         "covariances cannot be separated.", call. = FALSE)

  # REML does not depend on the basis of X, but the solver's Cholesky factors
  # of X'WX do: a covariate far from zero would cost them precision.
  qr_X <- qr(unname(X))
  X <- qr.Q(qr_X)

  R <- matrix(0, n, k)
  for (j in seq_len(k)) {
    rows <- seen[, j]
    fit <- stats::lm.fit(X[rows, , drop = FALSE], Y[rows, j])
    if (fit$rank < ncol(X))
      stop("`X` is rank deficient among the individuals observed for trait ",
           labels[j], ".", call. = FALSE)
    R[rows, j] <- fit$residuals
  }
  n_observed <- colSums(seen)
  y_scale <- sqrt(colSums(R^2) / pmax(n_observed - ncol(X), 1))
  y_size <- sqrt(colSums(Y^2) / n_observed)
  if (any(n_observed <= ncol(X)) || any(y_scale <= 1e-10 * y_size))
    stop("`X` leaves no residual variation in trait ",
         labels[n_observed <= ncol(X) | y_scale <= 1e-10 * y_size][1L], ".",
         call. = FALSE)
  together <- crossprod(seen)
  if (any(together == 0))
    stop("REML needs at least one individual with both traits of every pair: ",
         "their residual covariance is not identified otherwise.",
         call. = FALSE)
  Y <- sweep(Y, 2L, y_scale, "/")
  R <- sweep(R, 2L, y_scale, "/")

  # one rotated vector per individual with a gap, one column per gap
  gaps <- which(!seen, arr.ind = TRUE)
  gappy <- sort(unique(gaps[, 1L]))
  solver <- list(
    Y = crossprod(Q, Y), X = crossprod(Q, X),
    V = t(Q[gappy, , drop = FALSE]), lambda = as.double(lambda),
    gap_vector = match(gaps[, 1L], gappy), gap_trait = as.integer(gaps[, 2L]),
    levels = integer(), floor = .reml_floor)
  list(solver = solver,
       start = .reml_moments(crossprod(Q, R), lambda, n / together),
       residual = crossprod(R) / pmax(together - 1, 1),
       y_scale = y_scale, x_root = qr.R(qr_X), n_observed = n_observed)
}

# Moment estimates of G and E to start from: the crossproducts of the rotated
# residuals regressed on what the model expects of them, weighted as if G and E
# were equal. They need not be positive definite; src/reml.cpp sees to that.
# `scale` makes up for the zeros in the gaps.
.reml_moments <- function(R, lambda, scale) {
  w <- 1 / (1 + lambda)
  WR <- w * R
  products <- list(crossprod(WR, lambda * WR), crossprod(WR))
  S <- matrix(c(sum((w * lambda)^2), sum(w^2 * lambda),
                sum(w^2 * lambda), sum(w^2)), 2L)
  weights <- solve(S, tol = 0)
  lapply(1:2, function(r)
    (weights[r, 1L] * products[[1L]] + weights[r, 2L] * products[[2L]]) * scale)
}

# Generalized least squares estimates of the fixed effects (`beta`, term by
# trait) and of the effect of each gap (`gaps`), on the scale of the solver. The
# gaps are estimated first; with those taken off, the data are complete and the
# traits separate.
.reml_fixed <- function(d, G, E) {
  k <- ncol(d$Y)
  to_E <- solve(t(chol(E)))
  eig <- eigen(to_E %*% G %*% t(to_E), symmetric = TRUE)
  Tr <- crossprod(eig$vectors, to_E)              # T E T' = I, T G T' = diag(d)
  W <- 1 / (1 + outer(d$lambda, pmax(eig$values, 0)))
  gls <- function(a, M)
    solve(crossprod(d$X, W[, a] * d$X), crossprod(d$X, W[, a] * M))
  Y <- d$Y
  gaps <- numeric()
  if (length(d$gap_trait)) {
    Z <- tcrossprod(Y, Tr)
    H <- 0
    rhs <- 0
    for (a in seq_len(k)) {
      PV <- W[, a] * (d$V - d$X %*% gls(a, d$V))
      load <- Tr[a, d$gap_trait]
      H <- H + tcrossprod(load) *
        crossprod(d$V, PV)[d$gap_vector, d$gap_vector]
      rhs <- rhs + load * crossprod(PV, Z[, a])[d$gap_vector]
    }
    effects <- matrix(0, ncol(d$V), k)
    gaps <- solve(H, rhs)
    effects[cbind(d$gap_vector, d$gap_trait)] <- gaps
    Y <- Y - d$V %*% effects
  }
  Z <- tcrossprod(Y, Tr)
  B <- vapply(seq_len(k), function(a) drop(gls(a, Z[, a])),
              numeric(ncol(d$X)))
  list(beta = matrix(B, ncol(d$X), k) %*% solve(t(Tr)), gaps = gaps)
}

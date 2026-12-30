# Estimated breeding values from a marginalized fit.
#
# The animal models integrate the additive genetic effects out. That is what
# makes them scale to many individuals and many traits, and it is also why `u`
# is never reported: the sampler works on the marginal likelihood of the
# response, where `u` has already been summed away.
#
# Nothing stops it being recovered afterwards. The model says
#
#   y = X beta + u + e,   u ~ N(0, A (x) G),   e ~ N(0, I (x) E),
#
# and the best linear unbiased predictor of `u` given the data and given the
# covariance parameters is the conditional mean
#
#   u_hat = (A (x) G) V^-1 (y - X beta),   V = A (x) G + I (x) E
#         = Cov(u, y) Var(y)^-1 (y - X beta).
#
# That is a linear function of the response, so point predictions can use the
# mean of completed responses (see below).
#
# For complete data, the full response covariance is never formed. With
# A = Q diag(lambda) Q', the rotated
# response Q'y has independent records and record i has covariance
# lambda_i G + E, so
#
#   u_hat_rot[i, ] = lambda_i G (lambda_i G + E)^-1 (Q'y)[i, ],
#
# one k x k solve per individual instead of one N-by-N solve, and rotating back
# is one matrix product. This is the same eigendecomposition the model block
# already uses, recomputed here because it is O(N^3) once and the whole point is
# not to need the sampler's internals.

# The conditional distribution of u given the data, at fixed G, E and beta.
# Returns the predicted values and, optionally, their conditional variance:
#
#   Var(u | y) = A (x) G - (A (x) G) V^-1 (A (x) G),
#
# whose diagonal is what an approximate standard error and a reliability are
# built from. In the rotated basis this is block diagonal, one k x k block per
# record, and the marginal variance of individual n comes back by the same
# rotation: Var(u[n, k]) = sum_i Q[n, i]^2 * Var(u_rot[i, k]).
#
# With `estimated_beta`, beta is taken to be the generalized least squares
# estimate, and the variance is that of the prediction error, u_hat - u, which
# includes the error of beta: the prediction error variance of the mixed model
# equations.
.conditional_breeding_values <- function(Y, X, A, G, E, beta, se = TRUE,
                                         missing = NULL,
                                         estimated_beta = FALSE) {
  n <- nrow(Y)
  k <- ncol(Y)
  traits <- colnames(Y) %||% paste0("trait", seq_len(k))
  individuals <- rownames(Y) %||% as.character(seq_len(n))

  eig <- eigen(A, symmetric = TRUE)
  # A is positive semidefinite but rounding can leave a tiny negative value
  lambda <- pmax(eig$values, 0)
  Q <- eig$vectors

  residual <- Y - X %*% t(matrix(beta, nrow = k))
  rotated <- crossprod(Q, residual)

  u_rot <- matrix(0, n, k)
  variance <- if (se) matrix(0, n, k) else NULL
  has_gaps <- se && !is.null(missing) && any(missing)
  estimated <- has_gaps || (se && estimated_beta)
  inverse <- if (estimated) array(0, c(n, k, k)) else NULL
  gains <- if (estimated) array(0, c(n, k, k)) else NULL
  for (i in seq_len(n)) {
    # lambda_i G + E is positive definite whenever E is, which every model
    # guarantees: s_E > 0 times a correlation matrix, or s_E > 0 diagonal.
    precision <- lambda[i] * G + E
    # lambda_i G (lambda_i G + E)^-1, written transposed so that the solve runs
    # with G as the right-hand side rather than inverting first
    gain <- lambda[i] * t(solve(precision, G))
    u_rot[i, ] <- drop(gain %*% rotated[i, ])
    if (se) {
      conditional <- lambda[i] * G - gain %*% precision %*% t(gain)
      variance[i, ] <- diag(conditional)
      if (estimated) {
        inverse[i, , ] <- solve(precision)
        gains[i, , ] <- gain
      }
    }
  }

  values <- Q %*% u_rot
  dimnames(values) <- list(individuals, traits)
  if (!se)
    return(list(values = values, se = NULL, reliability = NULL))

  # The marginal variance of each prediction, rotating the per-record blocks
  marginal <- (Q^2) %*% variance
  if (estimated) {
    gaps <- if (has_gaps) which(missing, arr.ind = TRUE) else
      matrix(integer(), 0L, 2L)
    vectors <- t(Q[gaps[, 1L], , drop = FALSE])
    trait <- gaps[, 2L]
    if (estimated_beta) {
      # any basis of X gives the same variance, and this one is well scaled
      design <- crossprod(Q, qr.Q(qr(X)))
      vectors <- cbind(vectors, design[, rep(seq_len(ncol(X)), k)])
      trait <- c(trait, rep(seq_len(k), each = ncol(X)))
    }
    marginal <- marginal +
      .estimated_breeding_variance(Q, inverse, gains, vectors, trait)
  }
  standard_error <- sqrt(pmax(marginal, 0))
  dimnames(standard_error) <- list(individuals, traits)
  # the prior variance of individual n is A[n, n] * G[k, k], not G[k, k]
  reliability <- 1 - marginal / outer(diag(A), diag(G))
  # the diagonal of a conditional variance cannot exceed the unconditional one;
  # only rounding can push it past, so clamp rather than report 1 + 1e-16
  reliability <- pmin(pmax(reliability, 0), 1)
  dimnames(reliability) <- list(individuals, traits)
  list(values = values, se = standard_error, reliability = reliability)
}

# The variance that estimating part of the response adds to the predictions.
# Column c of the design of what is estimated is the rotated vector
# `weights[, c]` in trait `trait[c]`. For a missing response it is the rotated
# indicator of its individual: Var(u | y_obs) adds the variance of
# E[u | y_complete] over the missing responses, whose conditional precision is
# the missing block of V^-1. Fixed effects enter in the same way, with their
# generalized least squares precision X'V^-1 X.
.estimated_breeding_variance <- function(Q, inverse, gains, weights, trait) {
  n <- nrow(Q)
  k <- dim(inverse)[2L]
  m <- length(trait)
  precision <- matrix(0, m, m)
  for (a in seq_len(k)) for (b in seq_len(k)) {
    ia <- which(trait == a)
    ib <- which(trait == b)
    if (!length(ia) || !length(ib)) next
    precision[ia, ib] <- crossprod(weights[, ia, drop = FALSE],
                                   weights[, ib, drop = FALSE] * inverse[, a, b])
  }
  precision <- (precision + t(precision)) / 2
  L <- t(chol(precision))
  extra <- matrix(0, n, k)
  for (a in seq_len(k)) {
    coefficients <- matrix(0, n, m)
    for (b in seq_len(k)) {
      ib <- which(trait == b)
      if (length(ib))
        coefficients[, ib] <- weights[, ib, drop = FALSE] * gains[, a, b]
    }
    H <- Q %*% coefficients
    extra[, a] <- colSums(forwardsolve(L, t(H))^2)
  }
  extra
}

# The posterior mean of a completed dataset, over the draws imputed_data()
# returns. Averaging is legitimate here, unlike for a downstream analysis on
# imputed data: the predictor below is linear in the response, so the mean of
# the completed datasets gives the conditional mean of u at fixed G, E and beta
# (each draw imputes under its own parameters, so the match is approximate).
.completed_mean <- function(imputation) {
  completed <- imputation$Y
  d <- dim(completed)
  out <- apply(completed, c(1L, 2L), mean)
  matrix(out, nrow = d[1L], dimnames = dimnames(completed)[1:2])
}

#' Estimated breeding values (BLUPs)
#'
#' Predicts the additive genetic value of each individual from a fitted animal
#' model, on the response scale. The model itself integrates the breeding values
#' out and so never reports them; this recovers them by post-processing the fit,
#'   which gives the exact conditional mean for complete responses at posterior
#'   mean \code{G}, \code{E} and \code{beta}. With missing responses, point
#'   predictions use posterior imputations and are an approximation at those
#'   plug-in parameters.
#'
#' @param fit A fit from \code{\link{lmm_animal}} or
#'   \code{\link{lmm_animal_reml}}.
#' @param se Logical: also report the conditional standard error of each
#'   prediction and its reliability. Default \code{TRUE}.
#' @param ndraws Number of completed datasets to average over when the response
#'   had missing values; ignored when it is complete, and for REML fits.
#' @param seed Optional seed for those completions, so that a run is
#'   reproducible. The sampler's seed does not cover this step.
#' @return An object of class \code{stanimal_breeding_values}: a list with
#'   \code{values} (individuals by traits, on the response scale),
#'   \code{se} and \code{reliability} (the same shape, or \code{NULL} when
#'   \code{se = FALSE}), the \code{G} and \code{E} matrices used, and the
#'   individual and trait labels. \code{print()} shows the predictions of the
#'   first few individuals with their standard errors and reliabilities.
#' @details Write the model as \eqn{y = X\beta + u + e} with
#'   \eqn{u \sim N(0, A \otimes G)} and \eqn{e \sim N(0, I \otimes E)}. The
#'   predicted breeding values are the conditional means
#'   \deqn{\hat u = (A \otimes G) V^{-1} (y - X\beta), \quad V = A \otimes G + I \otimes E,}
#'   evaluated at the posterior means of \code{G}, \code{E} and \code{beta}.
#'   This is therefore an empirical Bayes estimate rather than a posterior: it
#'   does not propagate the uncertainty in the covariance parameters, and the
#'   standard errors below are conditional on them.
#'
#'   \code{se} is the square root of \eqn{\mathrm{Var}(u \mid y_\mathrm{observed})}
#'   at the same plug-in parameters. For complete responses it is based on
#'   \eqn{A \otimes G - (A \otimes G)V^{-1}(A \otimes G)}. For incomplete
#'   responses it accounts for the conditional uncertainty in the gaps rather
#'   than treating the imputations as observed.
#'   \code{reliability} is \eqn{1 - \mathrm{Var}(u_{nk} \mid y_\mathrm{observed})/(A_{nn}G_{kk})},
#'   the share of the individual's prior additive variance (which is
#'   \eqn{A_{nn}G_{kk}}, larger than \eqn{G_{kk}} for an inbred individual) that the prediction accounts for,
#'   between 0 and 1. A value near 1 means the individual's relatives and its own
#'   records pin its breeding value down; near 0 means the prediction is close to
#'   the population mean.
#'
#'   Predictions are deviations from the fixed effects, so they are on the scale
#'   of the trait and can be read as "this individual is above or below the mean
#'   of its group by this much".
#'
#'   Missing values are handled by averaging the completed datasets from
#'   \code{\link{imputed_data}} and predicting from that mean, which is not the
#'   approximation it looks like: the predictor is linear in the response, so
#'   plugging in \eqn{E[y \mid y_\mathrm{observed}]} gives
#'   \eqn{E[u \mid y_\mathrm{observed}]} at fixed \code{G}, \code{E} and
#'   \code{beta}. The imputed draws each use their own posterior draw of those
#'   parameters, so the match with the plug-in values is approximate and
#'   depends on the selected draws. The standard errors and reliabilities use
#'   the observed-data conditional variance at the plug-in parameters, not the
#'   variance across the imputed datasets and not full posterior uncertainty.
#'   Computing them with \eqn{m} gaps requires a dense \eqn{m} by \eqn{m}
#'   matrix and its Cholesky factorization; use \code{se = FALSE} to skip this
#'   cost when only predictions are needed.
#'
#'   For a fit from \code{\link{lmm_animal_reml}} the predictions are the usual
#'   BLUPs, at the REML estimates of \code{G} and \code{E} and the generalized
#'   least squares estimate of \code{beta}. Three things differ. Missing
#'   records need no imputation: the predictions condition on the observed ones
#'   exactly, so \code{ndraws} and \code{seed} are ignored. \code{se} is the
#'   square root of the prediction error variance, which includes the
#'   uncertainty of \code{beta}, as REML programs report it; the standard errors
#'   of \code{\link{lmm_animal}} fits take \code{beta} as known and are a little
#'   smaller. And \code{reliability} is \code{NA} for a trait whose genetic
#'   variance is estimated as zero, for which every prediction is zero.
#'
#'   Because \code{A} enters through its eigendecomposition, this is also a
#'   direct check on a fit: with \code{A} equal to the identity the predictions
#'   are ordinary ridge shrinkage of each individual's own residual, and with
#'   relatedness they borrow from relatives.
#' @seealso \code{\link{lmm_animal}}, \code{\link{lmm_animal_reml}},
#'   \code{\link{imputed_data}},
#'   \code{\link{draws_mean}}
#' @examples
#' \dontrun{
#' fit <- lmm_animal(Y, X, A, iter = 1000, warmup = 500,
#'                   chains = 2, cores = 2, refresh = 0)
#' ebv <- breeding_values(fit)
#' ebv                                   # first individuals, with reliability
#' head(ebv$values)                      # individuals x traits
#' range(ebv$reliability)
#'
#' # The predicted values are on the trait's scale, so they can be ranked
#' order(ebv$values[, 1], decreasing = TRUE)[1:5]
#' }
#' @export
#' @author Diogo Melo
breeding_values <- function(fit, se = TRUE, ndraws = 100, seed = NULL) {
  se <- .check_flag(se, "se")
  data <- .stanimal_data(fit, "its breeding values cannot be predicted")
  if (!identical(data$family, "animal"))
    stop("`breeding_values()` needs an animal model: `lm_phen_cov()` has no ",
         "genetic component, so there is no breeding value to predict.",
         call. = FALSE)

  if (inherits(fit, "stanimal_reml"))
    return(.reml_breeding_values(fit, data, se))

  Y <- data$Y
  n <- nrow(Y)
  k <- ncol(Y)
  traits <- .draw_traits(fit, NULL, k)

  # one pass over the draws, then the summaries: a fit that reports G and E
  # reports them on the response scale already, which is the scale the response
  # and the design are on
  d <- fit_draws(fit)
  G <- if ("G" %in% names(d)) draws_mean(d, "G") else NULL
  E <- if ("E" %in% names(d)) draws_mean(d, "E") else NULL
  if (is.null(G) || is.null(E)) {
    # a univariate fit reports the standard deviations, not the covariances
    sigma_G <- d$sigma_G
    sigma_E <- d$sigma_E
    if (is.null(sigma_G) || is.null(sigma_E))
      stop("this fit reports neither `G` and `E` nor `sigma_G` and `sigma_E`, ",
           "so the breeding values cannot be predicted from it.", call. = FALSE)
    G <- diag(rowMeans(sigma_G^2), k)
    E <- diag(rowMeans(sigma_E^2), k)
  }
  G <- matrix(G, k, k, dimnames = list(traits, traits))
  E <- matrix(E, k, k, dimnames = list(traits, traits))

  beta <- if ("beta" %in% names(d)) draws_mean(d, "beta") else NULL
  if (is.null(beta))
    stop("this fit does not report `beta`, so the fixed effects cannot be ",
         "removed before predicting.", call. = FALSE)
  beta <- matrix(beta, nrow = k)
  if (ncol(beta) != ncol(data$X))
    stop("this fit reports ", ncol(beta), " fixed effects but the design it ",
         "was given has ", ncol(data$X), " column(s).", call. = FALSE)

  missing <- is.na(Y)
  if (any(missing))
    Y <- .completed_mean(imputed_data(fit, ndraws = ndraws, seed = seed))

  predicted <- .conditional_breeding_values(Y, data$X, data$A, G, E, beta,
                                            se = se, missing = missing)
  structure(list(values = predicted$values, se = predicted$se,
                 reliability = predicted$reliability, G = G, E = E,
                 traits = traits, individuals = rownames(predicted$values)),
            class = "stanimal_breeding_values")
}

# BLUPs at the REML estimates. The gaps hold their expected values given the
# observed records, so the predictions condition on those exactly.
.reml_breeding_values <- function(fit, data, se) {
  predicted <- .conditional_breeding_values(
    data$Y_completed, data$X, data$A, fit$G, fit$E, fit$beta, se = se,
    missing = is.na(data$Y), estimated_beta = TRUE)
  traits <- rownames(fit$G)
  if (se) # a ratio of two zeros
    predicted$reliability[, is.na(diag(fit$corrG))] <- NA
  structure(list(values = predicted$values, se = predicted$se,
                 reliability = predicted$reliability, G = fit$G, E = fit$E,
                 traits = traits, individuals = rownames(predicted$values),
                 method = "REML"),
            class = "stanimal_breeding_values")
}

#' @rdname breeding_values
#' @param x An object from \code{breeding_values()}.
#' @param n Number of individuals to show. Default 4.
#' @param ... Unused; for method compatibility.
#' @export
print.stanimal_breeding_values <- function(x, n = 4L, ...) {
  values <- x$values
  n <- min(as.integer(n), nrow(values))
  cat("<stanimal_breeding_values>", nrow(values), "individual(s),",
      ncol(values), "trait(s),",
      if (identical(x$method, "REML")) "BLUP\n" else "empirical Bayes\n")
  plug_in <- if (identical(x$method, "REML"))
    "G and E at their REML estimates, beta by GLS; " else
      "G, E and beta at their posterior means; "
  if (is.null(x$reliability))
    cat(plug_in, "no standard errors requested\n", sep = "")
  else if (identical(x$method, "REML"))
    cat(plug_in, "reliability is 1 - PEV / (A_nn G_kk)\n", sep = "")
  else
    cat(plug_in, "reliability is 1 - Var(u | observed y) / (A_nn G_kk)\n",
        sep = "")

  selected <- seq_len(n)
  out <- data.frame(
    individual = rep(x$individuals[selected], times = ncol(values)),
    trait = rep(colnames(values), each = n),
    value = round(as.numeric(values[selected, , drop = FALSE]), 3),
    check.names = FALSE
  )
  if (!is.null(x$se)) {
    out$se <- round(as.numeric(x$se[selected, , drop = FALSE]), 3)
    out$reliability <- round(as.numeric(x$reliability[selected, , drop = FALSE]), 3)
  }
  print(out, row.names = FALSE)
  invisible(x)
}

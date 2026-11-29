# Timing at 16 traits, for comparison with the 8-trait example
#
# Same data, same priors, same sampler settings as R/opossum.R, with sixteen
# traits instead of eight, chosen by the same spread-of-correlations criterion.
# Two fits only, unstructured and two factors, to price the increase.

library(stanimal)

traits35 <- setdiff(names(opossum), c("id", "sex", "age"))
dat <- opossum

ok <- stats::complete.cases(dat[traits35]) & !is.na(dat$sex) & !is.na(dat$age)
resid <- sapply(traits35, function(trait)
  stats::residuals(stats::lm(stats::reformulate(c("sex", "age"), trait),
                             data = dat[ok, ])))
R <- stats::cor(resid)
dimnames(R) <- list(traits35, traits35)

set.seed(20261105)
best <- NULL; best_score <- -Inf
for (i in 1:50000) {
  set <- sample(traits35, 16L)
  sub <- R[set, set][lower.tri(diag(16))]
  ev <- eigen(R[set, set], symmetric = TRUE, only.values = TRUE)$values
  value <- stats::sd(abs(sub)) - 2 * max(0, ev[1] / sum(ev) - 0.30)
  if (value > best_score) { best_score <- value; best <- set }
}
traits <- sort(best)

dat16 <- dat[ok, ]
dat16[traits] <- log(dat16[traits])
ok16 <- stats::complete.cases(dat16[traits])
dat16 <- dat16[ok16, ]

Y <- as.matrix(dat16[traits]); rownames(Y) <- dat16$id
X <- stats::model.matrix(~ sex + age, data = dat16)
A <- opossum_grm[dat16$id, dat16$id]

ev <- eigen(R[traits, traits], symmetric = TRUE, only.values = TRUE)$values
cat("16 traits, PC1 share:", round(ev[1] / 16, 3),
    " mean |r|:", round(mean(abs(R[traits, traits][lower.tri(diag(16))])), 3),
    " N:", nrow(Y), "\n")

for (spec in list(list("unstructured"), list("factor-M2", 2L))) {
  label <- spec[[1]]
  elapsed <- system.time(
    fit <- if (label == "unstructured") {
      lmm_animal(Y, X, A, iter = 2000, warmup = 1000, chains = 4, cores = 4,
                 refresh = 0, seed = 20261105L)
    } else {
      lmm_animal(Y, X, A, iter = 2000, warmup = 1000, chains = 4, cores = 4,
                 refresh = 0, seed = 20261105L, genetic_structure = "factor",
                 n_factors = spec[[2]])
    })[["elapsed"]]
  dg <- fit$diagnostic_summary(quiet = TRUE)
  h2 <- draws_mean(fit, "h2", traits = traits)
  ess <- min(posterior::summarize_draws(fit$draws("G"),
                                        ess_bulk = posterior::ess_bulk)$ess_bulk,
             na.rm = TRUE)
  cat(sprintf("%-14s %5.0f s  h2 %.3f  ESS %4.0f  Rhat %.3f  td %d  div %d\n",
              label, elapsed, mean(h2), ess,
              max(fit$summary()$rhat, na.rm = TRUE),
              sum(dg$num_max_treedepth), sum(dg$num_divergent)))
}

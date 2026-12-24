# Two checks behind the paragraph on the number of factors in the supplement.
#
# 1. The number of factors suggest_n_factors() returns for the 20 replicates of
#    each recovery scenario (R/recovery_simulation.R). G has three factors in
#    Scenario A and no factor structure in Scenario B. The data sets are those of
#    R/recovery_replicates.R, whose workers use L'Ecuyer-CMRG.
# 2. The prior that the factor model puts on the communality of a trait at the
#    package defaults (hs_global_scale = 1, hs_slab_scale = 1, column_decay =
#    0.8), by simulation of the regularized horseshoe of animalModelGFactor.stan,
#    and the upper bound P(chi^2_M > 9) on the probability of a communality above
#    0.9, reached when every loading of the trait is at the slab.
#
# No model is fitted, and the script takes less than a minute. Run from the
# repository root with stanimal 0.10.0. Writes R/results/n_factors_suggested.csv
# (one row per replicate), R/results/communality_prior.csv and
# R/results/number_of_factors_meta.csv.

suppressMessages(library(stanimal))

n_reps  <- 20L
n_draws <- 400000L
RNGkind("L'Ecuyer-CMRG")
dir.create("R/results", showWarnings = FALSE)
source("R/recovery_simulation.R")

## Suggested number of factors --------------------------------------------------

suggested <- expand.grid(rep = seq_len(n_reps), scenario = c("A", "B"),
                         stringsAsFactors = FALSE)[, c("scenario", "rep")]
suggested$n_factors <- vapply(seq_len(nrow(suggested)), function(i) {
  sim <- simulate_replicate(suggested$scenario[i], suggested$rep[i])
  set.seed(suggested$rep[i])
  as.integer(suggest_n_factors(sim$Y, sim$X))
}, integer(1))

## Prior of the communality -----------------------------------------------------

communality_draws <- function(M, global = 1, slab = 1, decay = 0.8) {
  tau_global <- abs(rcauchy(n_draws, 0, global))
  r2 <- numeric(n_draws)
  for (m in seq_len(M)) {
    local <- (tau_global * abs(rcauchy(n_draws)) * decay^(m - 1))^2
    r2 <- r2 + slab^2 * local / (slab^2 + local) * rnorm(n_draws)^2
  }
  r2 / (1 + r2)
}

set.seed(20261224)
communality <- do.call(rbind, lapply(c(1L, 2L, 3L, 5L), function(M) {
  x <- communality_draws(M)
  data.frame(M = M, mean = mean(x), median = median(x),
             p_above_0.9 = mean(x > 0.9),
             bound_above_0.9 = pchisq(9, M, lower.tail = FALSE))
}))

## Output -----------------------------------------------------------------------

write.csv(suggested, "R/results/n_factors_suggested.csv", row.names = FALSE)
write.csv(communality, "R/results/communality_prior.csv", row.names = FALSE)
write.csv(data.frame(stanimal = as.character(packageVersion("stanimal")),
                     R = as.character(getRversion()), reps = n_reps,
                     draws = n_draws),
          "R/results/number_of_factors_meta.csv", row.names = FALSE)

cat("Replicates by suggested number of factors:\n")
print(table(scenario = suggested$scenario, n_factors = suggested$n_factors))
cat("\nPrior of the communality at the package defaults:\n")
print(communality, digits = 3, row.names = FALSE)

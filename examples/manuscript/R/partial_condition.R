# Condition numbers of the partial-correlation construction at 12 traits
#
# The Scenario B footnote of the recovery study quotes how ill conditioned
# random_covariance(method = "partial") is without the bound that
# R/recovery_simulation.R imposes, and how often a draw falls below it. This
# draws the correlation matrices the same way (12 traits, the same variance
# range, which does not affect the correlation matrix) and writes
#
#   R/results/partial_condition.csv   quantity, value
#
# Run from the manuscript root (no Stan fit, about 30 seconds):
#   Rscript R/partial_condition.R

suppressMessages(library(stanimal))

n_draws <- 100000L
n_traits <- 12L
bound <- 1e4
set.seed(20261128)
condition <- vapply(seq_len(n_draws), function(i) {
  G <- random_covariance(n_traits, min_var = 0.25, max_var = 0.6,
                         method = "partial")
  ev <- eigen(stats::cov2cor(G), symmetric = TRUE, only.values = TRUE)$values
  max(ev) / min(ev)
}, numeric(1))

out <- data.frame(
  quantity = c("n_draws", "n_traits", "bound", "median_condition",
               "condition_q25", "condition_q75", "share_below_bound",
               "draws_per_accepted"),
  value = c(n_draws, n_traits, bound, stats::median(condition),
            stats::quantile(condition, 0.25, names = FALSE),
            stats::quantile(condition, 0.75, names = FALSE),
            mean(condition < bound), 1 / mean(condition < bound)))
write.csv(out, "R/results/partial_condition.csv", row.names = FALSE)
print(out, digits = 4, row.names = FALSE)

# Numbers and table bodies for the section "Where REML fails", from the results
# of R/reml_limits.R. Prints them.
#   Rscript R/reml_limits_tables.R [results folder]
# The folder is R/results (the default, size axis in G and E) or
# R/results/size_in_G_only.
dir <- c(commandArgs(trailingOnly = TRUE), "R/results")[1]
read <- function(name) read.csv(file.path(dir, paste0(name, ".csv")))
exact <- read("reml_limits_exact"); fits <- read("reml_limits"); stan <- read("reml_limits_stanimal")
integ <- read("reml_limits_integration"); prior <- read("reml_prior_limits")
options(width = 170)
pct <- function(x) sprintf("%.0f", 100 * x)

cat("\n% tab:reml_singular, left: N = 600, over the five integrations\n")
e <- exact[exact$N == 600, ]
left <- tapply(e$boundary, e[c("K", "h2")], mean); print(tapply(e$boundary, e[c("K", "h2")], length))
right <- tapply(integ$boundary, integ[c("K", "integration")], mean)
for (k in rownames(left))
  cat(k, "&", paste(pct(left[k, ]), collapse = " & "), "&",
      paste(if (k %in% rownames(right)) pct(right[k, ]) else rep("---", 5), collapse = " & "), "\\\\\n")
cat("\nMarginal shares\n")
for (v in c("h2", "K", "N", "integration")) print(round(100 * tapply(exact$boundary, exact[[v]], mean), 1))
cat("K = 12, N = 1200:", pct(mean(exact$boundary[exact$K == 12 & exact$N == 1200])), "\n")
print(colSums(exact[c("G_singular", "E_singular", "boundary")])); cat("only E:", sum(!exact$G_singular), sum(exact$E_singular & !exact$G_singular), "\n")
g <- glm(boundary ~ factor(K) + integration, binomial, integ); print(coef(summary(g))["integration", ])
print(coef(summary(update(g, . ~ . + log(true_min_canonical_h2))))["integration", ])

cat("\n% tab:reml_engines\n")
fits$failed <- fits$outcome != "converged"
for (en in c("asreml", "sommer", "wombat")) for (s in c("default", "helped")) {
  x <- fits[fits$engine == en & fits$setting == s, ]; b <- x[x$boundary, ]
  cat(en, s, "&", sum(x$failed[!x$boundary]), "&", sum(b$outcome %in% c("not converged", "time limit")), "&",
      sum(b$outcome == "converged short of the optimum"), "&", sum(!b$failed), "&",
      sprintf("%.3f & %.2f", median(b$gap, na.rm = TRUE), median(b$G_mse, na.rm = TRUE)), "\\\\\n")
}
cat("interior", sum(!stan$boundary), "boundary", sum(stan$boundary), "\n")
print(aggregate(gap ~ engine + setting + outcome, fits[fits$boundary, ], median))

cat("\nDefault prior against the optimum\n")
cat("largest Rhat", max(stan$rhat), " smallest ESS", min(stan$min_ess), " divergences", sum(stan$divergences), "\n")
print(t(sapply(split(stan, stan$boundary), function(x) c(
  n = nrow(x), G_mse = median(x$G_mse), reml_G_mse = median(x$reml_G_mse), lower = sum(x$G_mse < x$reml_G_mse),
  above1 = sum(x$G_mse > 1), reml_above1 = sum(x$reml_G_mse > 1), h2_true = median(x$h2_true),
  h2 = median(x$h2_est), reml_h2 = median(x$reml_h2), h2_bias = median(x$h2_est - x$h2_true),
  reml_bias = median(x$reml_h2 - x$h2_true), r_rmse = median(x$r_rmse), reml_r = median(x$reml_r_rmse, na.rm = TRUE),
  cov_h2 = mean(x$h2_coverage), cov_r = mean(x$r_coverage), min_true = median(x$min_canonical_true),
  min_est = median(x$min_canonical), cov_min = mean(x$min_canonical_low <= x$min_canonical_true &
                                                      x$min_canonical_true <= x$min_canonical_high)))), digits = 3)
cat("\nThe same, for the data sets of R/prior_limits.R\n")
p <- split(prior, prior$case)
print(do.call(rbind, lapply(p, function(x) data.frame(
  varied = x$varied[1], h2 = x$h2[1], N = x$N[1], K = x$K[1], boundary = mean(x$boundary),
  default = median(x$default_G_mse), reml = median(x$reml_G_mse), lower = sum(x$default_G_mse < x$reml_G_mse),
  default_r = median(x$default_r_rmse), reml_r = median(x$reml_r_rmse, na.rm = TRUE)))), digits = 2, row.names = FALSE)

# Table bodies of the Supporting Information for the design in which only G has a
# size axis (R/results/size_in_G_only), and for the size and shape scores of
# R/prior_limits.R in both designs. Prints them.
#   Rscript R/size_in_G_only_tables.R
# The REML tables of this design come from
#   Rscript R/reml_limits_tables.R R/results/size_in_G_only
new <- "R/results/size_in_G_only/"
med <- function(x) stats::median(x, na.rm = TRUE)

cat("\n% tab:size_shape_G_only\n")
runs <- Map(function(s, n) data.frame(read.csv(paste0(new, "size_shape_mixing", s, ".csv"))[
  c("level", "rep", "arm", "G_relative_mse", "corrG_relative_mse", "h2_relative_mse", "h2_mean_true",
    "h2_mean_est", "abs_rG_mean_true", "abs_rG_mean_est", "h2_coverage", "corrG_coverage", "G_ess_per_kgrad")], N = n),
  c("", "_n1200", "_n2400"), c(600, 1200, 2400))
x <- do.call(rbind, runs)
base <- x[x$arm == "raw", c("level", "rep", "N", "G_ess_per_kgrad")]; names(base)[4] <- "ess0"
x <- merge(x, base)
arms <- c(raw = "raw, default", "raw traits" = "\\quad LKJ on the traits", "raw factor M3" = "raw, three factors",
          "raw size" = "raw, size prior", ss = "size and shape", "ss LKJ(4)" = "\\quad LKJ(4)",
          "ss pooled" = "\\quad default prior")
for (n in c(600, 1200, 2400)) for (l in c(0.2, 0.6)) for (a in names(arms)) {
  d <- x[x$N == n & x$level == l & x$arm == a, ]
  if (!nrow(d)) next
  cat(if (a == "raw") sprintf("%s & %.1f", sub("([0-9])([0-9]{3})$", "\\1{,}\\2", n), l) else " & ", "&", arms[[a]], "&",
      sprintf("%.3f & %.3f & %.3f & %.2f & %.2f & %.0f & %.0f & %s \\\\\n", med(d$G_relative_mse), med(d$corrG_relative_mse),
              med(d$h2_relative_mse), med(d$h2_mean_est / d$h2_mean_true), med(d$abs_rG_mean_est / d$abs_rG_mean_true),
              100 * mean(d$h2_coverage), 100 * mean(d$corrG_coverage),
              if (a == "raw") "---" else sprintf("%.2f", med(d$G_ess_per_kgrad / d$ess0))))
}

cat("\n% tab:prior_limits_G_only\n")
shared <- read.csv("R/results/prior_limits_scores.csv"); scores <- read.csv(paste0(new, "prior_limits_scores.csv"))
priors <- read.csv(paste0(new, "prior_limits.csv"))
labels <- c("Reference", "$h^2 = 0.05$", "$h^2 = 0.1$", "$h^2 = 0.2$", "$h^2 = 0.5$", "$N = 150$", "$N = 300$",
  "$N = 1{,}200$", "$K = 2$", "$K = 3$", "$K = 12$", "Integration $0$", "Integration $0.2$", "Integration $0.6$",
  "Opposed, $h^2 = 0.1$", "Opposed, $h^2 = 0.35$", "Modules, $h^2 = 0.1$", "Modules, $h^2 = 0.35$",
  "$N = 150$, $h^2 = 0.05$, $K = 6$", "$N = 150$, $h^2 = 0.1$, $K = 6$", "$N = 150$, $h^2 = 0.05$, $K = 12$")
f2 <- function(v) if (all(is.na(v))) "---" else sprintf("%.2f", med(v))
flagged <- function(d) if (nrow(d)) sum(d$axis_gap_low > 0 | d$axis_gap_high < 0) else "---"
for (k in seq_along(labels)) {
  s <- shared[shared$case == k, ]; g <- scores[scores$case == k, ]
  p <- split(priors[priors$case == k, ], priors$arm[priors$case == k])
  cat(labels[k], "&", if (nrow(s)) sprintf("%.3f", med(s$G_mse)) else "---", "&", f2(s$r_slope), "&", flagged(s), "&",
      paste(sprintf("%.3f", c(med(p$default$G_mse), med(p$traits$G_mse), med(p$size$G_mse), med(g$G_mse),
                              med(p$iw_half$G_mse), med(p$iw_small$G_mse))), collapse = " & "), "&",
      f2(p$default$r_slope), "&", f2(p$size$r_slope), "&", f2(g$r_slope), "&", flagged(g), "\\\\\n")
}

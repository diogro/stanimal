# Figure and table for the size-and-shape simulation
#
# Reads the per-fit rows written by R/size_shape_mixing.R at N = 600 (two
# integration levels, six arms, 20 replicates) and at N = 1,200 and 2,400
# (integration 0.6; the default, the LKJ prior on the traits and size-shape; 10
# replicates), and draws, for the default and four alternatives in each of the
# four conditions,
#
#   A  relative MSE of G
#   B  direction of the error: the estimated over the true trait-average h2 and
#      mean absolute genetic correlation
#   C  coverage: share of the 95% intervals that contain the true value
#   D  sampling efficiency: minimum bulk ESS of G per 1,000 gradient
#      evaluations. Per gradient rather than per second, because wall time
#      depends on what else the machine is running.
#
# LKJ(4) on the size and shape scores is only in the table.
#
# and writes the medians quoted in the text as R/results/size_shape_table.csv.
#
# Run from the manuscript root, after the three runs of R/size_shape_mixing.R:
#   Rscript R/size_shape_figures.R
# Writes R/figures/size_shape.{pdf,svg} and R/results/size_shape_table.csv.

suppressMessages({
  library(ggplot2)
  library(patchwork)
})

read_run <- function(file, n) {
  d <- read.csv(file)
  d$N <- n
  d
}
runs <- list(read_run("R/results/size_shape_mixing.csv", 600L),
             read_run("R/results/size_shape_mixing_n1200.csv", 1200L),
             read_run("R/results/size_shape_mixing_n2400.csv", 2400L))
# the N = 600 run has the size-prior columns (rho, integration) as well
common <- Reduce(intersect, lapply(runs, names))
rows <- do.call(rbind, lapply(runs, `[`, common))
# "raw" is the default model; "raw traits" has prior_basis = "traits", LKJ and
# beta priors on the traits themselves. Default first, everywhere.
arm_labels <- c(raw = "default",
                "raw traits" = "LKJ on the traits",
                "raw size" = "size prior",
                "raw factor M3" = "three factors",
                ss = "size and shape scores",
                "ss LKJ(4)" = "size and shape scores, LKJ(4)")
# the first three as in R/prior_limits_figures.R
arm_colours <- c("#B2182B", "#4D4D4D", "#1B7837", "#E08214", "#762A83")
arm_shapes <- c(16, 15, 17, 6, 1)
names(arm_colours) <- names(arm_shapes) <- arm_labels[1:5]
# the stored results also hold a shared size prior, removed from stanimal in
# 0.10.0
rows <- rows[rows$arm %in% names(arm_labels), ]
rows$arm <- factor(arm_labels[rows$arm], arm_labels)
rows$h2_ratio <- rows$h2_mean_est / rows$h2_mean_true
rows$rG_ratio <- rows$abs_rG_mean_est / rows$abs_rG_mean_true

shown <- rows[rows$arm %in% arm_labels[1:5], ]
shown$arm <- droplevels(shown$arm)
conditions <- c("0.2\n600", "0.6\n600", "0.6\n1,200", "0.6\n2,400")
shown$condition <- factor(sprintf("%.1f\n%s", shown$level,
                                  format(shown$N, big.mark = ",", trim = TRUE)), conditions)
long <- function(columns, labels) do.call(rbind, lapply(seq_along(columns), function(i)
  data.frame(shown[c("condition", "arm")], quantity = factor(labels[i], labels),
             value = shown[[columns[i]]])))

dodge <- position_dodge(width = 0.75)
jitter <- position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75, seed = 1)
scales <- list(scale_colour_manual(values = arm_colours, drop = FALSE),
               scale_shape_manual(values = arm_shapes, drop = FALSE),
               labs(x = "integration, individuals", colour = NULL, shape = NULL),
               theme_bw(), theme(panel.grid.major.x = element_blank()))
# replicates as small dots, their median as the symbol of the fit
replicates <- list(
  geom_point(aes(group = arm), position = jitter, shape = 16, size = 0.6, alpha = 0.35,
             show.legend = FALSE),
  stat_summary(aes(shape = arm), fun = stats::median, geom = "point", size = 2.1,
               position = dodge))

panel_a <- ggplot(shown, aes(condition, G_relative_mse, colour = arm)) +
  replicates + scale_y_log10() + scales + labs(y = "relative MSE of G")

panel_b <- ggplot(long(c("h2_ratio", "rG_ratio"),
                       c("heritability", "|genetic correlation|")),
                  aes(condition, value, colour = arm)) +
  geom_hline(yintercept = 1, linetype = 2) +
  replicates + facet_wrap(~quantity, nrow = 1) + scales +
  labs(y = "estimate / truth")

# over all intervals of a condition, so one value per fit
coverage <- aggregate(value ~ condition + arm + quantity,
                      long(c("h2_coverage", "corrG_coverage"),
                           c("heritabilities", "genetic correlations")), mean)
panel_c <- ggplot(coverage, aes(condition, 100 * value, colour = arm, shape = arm)) +
  geom_hline(yintercept = 95, linetype = 2) +
  geom_point(position = dodge, size = 2.1) + facet_wrap(~quantity, nrow = 1) + scales +
  coord_cartesian(ylim = c(0, 100)) + labs(y = "coverage of 95% intervals (%)")

panel_d <- ggplot(shown, aes(condition, G_ess_per_kgrad, colour = arm)) +
  replicates + scale_y_log10() + scales +
  labs(y = "minimum ESS of G\nper 1,000 gradients")

figure <- (panel_a | panel_b) / (panel_c | panel_d) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")
ggsave("R/figures/size_shape.pdf", figure, width = 9.6, height = 7.4)
ggsave("R/figures/size_shape.svg", figure, width = 9.6, height = 7.4)

## Table -------------------------------------------------------------------------

med <- function(x) stats::median(x)
cells <- split(rows, list(rows$N, rows$level, rows$arm), drop = TRUE)
table <- do.call(rbind, lapply(cells, function(d) data.frame(
  N = d$N[1], integration = d$level[1], arm = as.character(d$arm[1]),
  replicates = nrow(d),
  G_mse = med(d$G_relative_mse), corrG_mse = med(d$corrG_relative_mse),
  h2_mse = med(d$h2_relative_mse),
  h2_true = med(d$h2_mean_true), h2_est = med(d$h2_mean_est),
  h2_ratio = med(d$h2_ratio),
  rG_true = med(d$abs_rG_mean_true), rG_est = med(d$abs_rG_mean_est),
  rG_ratio = med(d$rG_ratio),
  h2_coverage = mean(d$h2_coverage), corrG_coverage = mean(d$corrG_coverage),
  G_min_ess = med(d$G_min_ess_bulk), G_ess_per_s = med(d$G_ess_per_s),
  G_ess_per_s_ratio = med(d$G_ess_per_s_ratio),
  G_ess_per_kgrad = med(d$G_ess_per_kgrad),
  G_ess_per_kgrad_ratio = med(d$G_ess_per_kgrad_ratio),
  ess_per_kgrad_better = sum(d$G_ess_per_kgrad_ratio > 1),
  G_min_ess_range = sprintf("%.0f-%.0f", min(d$G_min_ess_bulk),
                            max(d$G_min_ess_bulk)),
  G_pc1_share = med(d$G_pc1_share),
  max_rhat = max(d$G_max_rhat), divergences = sum(d$divergences),
  G_basis_condition = med(d$G_basis_condition))))
table <- table[order(table$N, table$integration,
                     match(table$arm, arm_labels)), ]
write.csv(table, "R/results/size_shape_table.csv", row.names = FALSE)
options(width = 220)
print(table, digits = 3, row.names = FALSE)
cat("\nWrote R/figures/size_shape.{pdf,svg} and R/results/size_shape_table.csv\n")

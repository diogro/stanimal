# Figure and table for the size-and-shape simulation
#
# Reads the per-fit rows written by R/size_shape_mixing.R at N = 600 (two
# integration levels, seven arms, 20 replicates) and at N = 1,200 and 2,400
# (integration 0.6; the default, the old prior and size-shape; 10 replicates),
# and draws
#
#   A  recovery at N = 600: relative MSE of G, the genetic correlations and h2
#   B  direction of the error at integration 0.6 as N grows: the estimated
#      over the true trait-average h2 and mean absolute genetic correlation
#   C  sampling efficiency: minimum bulk ESS of G per 1,000 gradient
#      evaluations, relative to the raw fit of the same replicate. Per
#      gradient rather than per second, because wall time depends on what else
#      the machine is running (the per-second ratios moved by 10-30% between
#      two runs of the same seeds); the two agree in direction everywhere.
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
# "raw" has the default prior basis; "raw traits" has prior_basis = "traits",
# LKJ and beta priors on the traits themselves (the old prior).
arm_labels <- c(raw = "raw traits, unstructured",
                "raw traits" = "raw traits, LKJ on the traits",
                "raw factor M3" = "raw traits, three factors",
                "raw size" = "raw traits, size prior",
                "raw shared size" = "raw traits, shared size prior",
                ss = "size and shape, LKJ(2)",
                "ss LKJ(4)" = "size and shape, LKJ(4)")
arm_colours <- c("#B2182B", "#4D4D4D", "#EF8A62", "#1B7837", "#7FBF7B",
                 "#2166AC", "#67A9CF")
names(arm_colours) <- arm_labels
# result files written before the h2 control arm was dropped still carry it
rows <- rows[rows$arm %in% names(arm_labels), ]
rows$arm <- factor(arm_labels[rows$arm], arm_labels)
rows$h2_ratio <- rows$h2_mean_est / rows$h2_mean_true
rows$rG_ratio <- rows$abs_rG_mean_est / rows$abs_rG_mean_true

dodge <- position_dodge(width = 0.7)
jitter <- position_jitterdodge(jitter.width = 0.12, dodge.width = 0.7,
                               seed = 1)
points <- function(...)
  # show.legend = TRUE draws a key for every arm even in panels that lack
  # some, so the three legends are identical and patchwork collects one
  list(geom_point(position = jitter, alpha = 0.45, size = 0.9,
                  show.legend = TRUE, ...),
       stat_summary(fun = stats::median, geom = "point", shape = 95,
                    size = 9, position = dodge, show.legend = FALSE))
colours <- scale_colour_manual(values = arm_colours, limits = unname(arm_labels),
                               drop = FALSE)

## A: recovery at N = 600 -------------------------------------------------------

n600 <- rows[rows$N == 600L, ]
mse <- rbind(
  data.frame(n600[, c("level", "arm")], quantity = "G",
             value = n600$G_relative_mse),
  data.frame(n600[, c("level", "arm")], quantity = "genetic correlations",
             value = n600$corrG_relative_mse),
  data.frame(n600[, c("level", "arm")], quantity = "heritabilities",
             value = n600$h2_relative_mse))
mse$quantity <- factor(mse$quantity, unique(mse$quantity))
mse$level <- factor(sprintf("%.1f", mse$level))
panel_a <- ggplot(mse, aes(level, value, colour = arm)) +
  points() + colours +
  scale_y_log10() +
  facet_wrap(~quantity, nrow = 1) +
  labs(x = "integration", y = "relative MSE", colour = NULL,
       title = "Recovery, 600 individuals") +
  theme_bw()

## B: direction of the error as N grows ----------------------------------------

high <- rows[rows$level == 0.6 & rows$arm %in% arm_labels[c("raw", "raw traits", "ss")], ]
bias <- rbind(
  data.frame(high[, c("N", "arm")], quantity = "mean heritability",
             value = high$h2_ratio),
  data.frame(high[, c("N", "arm")], quantity = "mean |genetic correlation|",
             value = high$rG_ratio))
bias$quantity <- factor(bias$quantity, unique(bias$quantity))
bias$N <- factor(format(bias$N, big.mark = ","), c("  600", "1,200", "2,400"))
panel_b <- ggplot(bias, aes(N, value, colour = arm)) +
  geom_hline(yintercept = 1, linetype = 2) +
  points() + colours +
  facet_wrap(~quantity, nrow = 1) +
  coord_cartesian(ylim = c(0, NA)) +
  labs(x = "individuals", y = "estimate / truth", colour = NULL,
       title = "Integration 0.6") +
  theme_bw()

## C: sampling efficiency -------------------------------------------------------

eff <- rows[rows$arm != arm_labels[["raw"]], ]
eff$setting <- factor(sprintf("%.1f, N = %s", eff$level,
                              format(eff$N, big.mark = ",", trim = TRUE)),
                      c("0.2, N = 600", "0.6, N = 600", "0.6, N = 1,200",
                        "0.6, N = 2,400"))
panel_c <- ggplot(eff, aes(setting, G_ess_per_kgrad_ratio, colour = arm)) +
  geom_hline(yintercept = 1, linetype = 2) +
  points() + colours +
  scale_y_log10() +
  labs(x = "integration, individuals",
       y = "ESS of G per gradient / raw", colour = NULL,
       title = "Sampling efficiency") +
  theme_bw()

figure <- panel_a / (panel_b | panel_c) +
  plot_layout(guides = "collect", heights = c(1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom") &
  guides(colour = guide_legend(nrow = 3, override.aes = list(size = 2.5, alpha = 1)))
ggsave("R/figures/size_shape.pdf", figure, width = 11, height = 8.6)
ggsave("R/figures/size_shape.svg", figure, width = 11, height = 8.6)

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

# Figure and tables for the simulation on when each prior fails
#
# Reads R/results/prior_limits.csv, written by R/prior_limits.R, and draws one
# column per varied condition and one row per quantity: the relative MSE of G,
# the estimated over the true trait-average heritability, and the slope of the
# estimated on the true genetic correlations. Points are medians over the
# replicates and bars their interquartile range.
#
# Run from the manuscript root:
#   Rscript R/prior_limits_figures.R [results folder]
# The folder is R/results (the default, size axis in G and E) or
# R/results/size_in_G_only. Writes prior_limits_gaps.csv there and
# R/figures/prior_limits.{pdf,svg} (prior_limits_G_only for the second), and prints
# the bodies of the tables of the Supporting Information. The figure of the main text
# is drawn by R/two_designs_figures.R.

suppressMessages(library(ggplot2))

dir <- c(commandArgs(trailingOnly = TRUE), "R/results")[1]
rows <- read.csv(file.path(dir, "prior_limits.csv"))
arm_labels <- c(default = "default", traits = "LKJ on the traits", size = "size prior",
                iw_half = "inverse-Wishart, V = I/2",
                iw_small = "inverse-Wishart, V = 0.02 I")
arm_colours <- c("#B2182B", "#4D4D4D", "#1B7837", "#2166AC", "#67A9CF")
names(arm_colours) <- arm_labels
rows$prior <- factor(arm_labels[rows$arm], arm_labels)

## Figure ----------------------------------------------------------------------

# the reference case is one level of each of the four varied conditions
panels <- c(h2 = "heritability", N = "individuals", K = "traits", integration = "integration")
varied <- do.call(rbind, lapply(names(panels), function(v) {
  d <- rows[rows$varied %in% c("reference", v), ]
  data.frame(d, panel = panels[[v]], level = format(d[[v]], big.mark = ",", trim = TRUE,
                                                    drop0trailing = TRUE), order = d[[v]])
}))
hard <- rows[rows$varied %in% c("weak", "opposed", "modules"), ]
hard <- data.frame(hard,
  panel = ifelse(hard$varied == "weak", "N = 150", hard$varied),
  level = ifelse(hard$varied == "weak", sprintf("%g\nK = %d", hard$h2, hard$K),
                 sprintf("%g", hard$h2)),
  order = 10 * hard$K + hard$h2)
d <- rbind(varied, hard)
d$panel <- factor(d$panel, c(unname(panels), "N = 150", "opposed", "modules"))
keys <- unique(d[order(d$panel, d$order), c("panel", "level")])
d$x <- factor(paste(d$panel, d$level, sep = "|"), paste(keys$panel, keys$level, sep = "|"))

quantities <- c(G_mse = "relative MSE of G", h2_ratio = "h\u00b2, estimate / truth",
                r_slope = "slope of the correlations")
d$h2_ratio <- d$h2_est / d$h2_true
long <- do.call(rbind, lapply(names(quantities), function(q)
  data.frame(d[c("panel", "x", "prior")], quantity = quantities[[q]], value = d[[q]])))
long <- long[!is.na(long$value), ]
long$quantity <- factor(long$quantity, unname(quantities))
middle <- aggregate(value ~ panel + x + prior + quantity, long, function(v)
  stats::quantile(v, c(0.25, 0.5, 0.75)))
middle <- data.frame(middle[1:4], low = middle$value[, 1], median = middle$value[, 2],
                     high = middle$value[, 3])
truth <- data.frame(quantity = factor(quantities[2:3], unname(quantities)), y = 1)

row_plot <- function(q, log, last) {
  m <- middle[middle$quantity == q, ]
  p <- ggplot(m, aes(x, median, colour = prior, shape = prior)) +
    # every condition in every row, though the slope is undefined at integration 0
    geom_blank(aes(x, y), data.frame(unique(middle[c("panel", "x")]), y = 1),
               inherit.aes = FALSE) +
    geom_hline(data = truth[truth$quantity == q, ], aes(yintercept = y), linetype = 2) +
    geom_linerange(aes(ymin = low, ymax = high), position = position_dodge(0.7), alpha = 0.5) +
    geom_point(position = position_dodge(0.7), size = 1.5) +
    facet_grid(cols = vars(panel), scales = "free_x", space = "free_x", drop = TRUE) +
    scale_colour_manual(values = arm_colours) +
    scale_shape_manual(values = c(16, 15, 17, 18, 5)) +
    scale_x_discrete(labels = function(x) sub(".*\\|", "", x)) +
    labs(x = NULL, y = q, colour = NULL, shape = NULL) +
    theme_bw() + theme(panel.grid.major.x = element_blank(),
                       axis.text.x = element_text(size = 7.5))
  if (log) p <- p + scale_y_log10()
  if (q != quantities[[1]]) p <- p + theme(strip.text = element_blank(),
                                           strip.background = element_blank())
  if (!last) p <- p + theme(axis.text.x = element_blank())
  p
}
suppressMessages(library(patchwork))
figure <- row_plot(quantities[[1]], TRUE, FALSE) / row_plot(quantities[[2]], TRUE, FALSE) /
  row_plot(quantities[[3]], FALSE, TRUE) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom") &
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
figure_name <- if (basename(dir) == "size_in_G_only") "prior_limits_G_only" else "prior_limits"
ggsave(paste0("R/figures/", figure_name, ".pdf"), figure, width = 9.6, height = 7.6)
ggsave(paste0("R/figures/", figure_name, ".svg"), figure, width = 9.6, height = 7.6)

## Table -----------------------------------------------------------------------

name_case <- function(r) switch(r$varied, reference = "Reference",
  h2 = sprintf("$h^2 = %g$", r$h2), N = sprintf("$N = %s$", format(r$N, big.mark = "{,}")),
  K = sprintf("$K = %d$", r$K), integration = sprintf("Integration $%g$", r$integration),
  weak = sprintf("$N = 150$, $h^2 = %g$, $K = %d$", r$h2, r$K),
  opposed = sprintf("Opposed, $h^2 = %g$", r$h2), modules = sprintf("Modules, $h^2 = %g$", r$h2))
# one row per condition, one column per prior, in the order of arm_labels
block <- function(d, q, f, digits) vapply(names(arm_labels), function(a) {
  x <- d[[q]][d$arm == a]
  if (anyNA(x)) "---" else sprintf(paste0("%.", digits, "f"), f(x))
}, "")
print_table <- function(line) for (cs in unique(rows$case)) {
  d <- rows[rows$case == cs, ]
  cat("    ", paste(c(name_case(d[1, ]), line(d)), collapse = " & "), " \\\\\n", sep = "")
}
rows$h2_cover <- 100 * rows$h2_coverage
rows$r_cover <- 100 * rows$r_coverage
cat("% Table tab:prior_limits\n")
print_table(function(d) c(block(d, "G_mse", stats::median, 3),
                          sprintf("%.2f", stats::median(d$h2_true)),
                          block(d, "h2_est", stats::median, 2)))
cat("% Table tab:prior_limits_corr\n")
print_table(function(d) c(block(d, "r_slope", stats::median, 2), block(d, "h2_cover", mean, 0),
                          block(d, "r_cover", mean, 0)))

## How far each prior moves from the default -------------------------------------
# The size prior is suggested as a check on the default, so this asks whether the
# distance between two fits of the same data says anything about the error of
# the default: between conditions (medians) and within them (rank correlation
# after ranking the replicates of each condition).

wide <- reshape(rows[c("case", "rep", "arm", "G_mse", "h2_est", "r_mean_est")],
                idvar = c("case", "rep"), timevar = "arm", direction = "wide")
gaps <- do.call(rbind, lapply(c("size", "traits"), function(a) data.frame(
  case = wide$case, prior = a, default_error = wide$G_mse.default,
  r_gap = abs(wide[[paste0("r_mean_est.", a)]] - wide$r_mean_est.default),
  h2_gap = abs(log(wide[[paste0("h2_est.", a)]] / wide$h2_est.default)))))
within_rank <- function(d, q) {
  r <- function(x) stats::ave(x, d$case, FUN = rank)
  stats::cor(r(d[[q]]), r(d$default_error))
}
cat("Rank correlation with the error of the default, within conditions\n")
for (a in c("size", "traits")) {
  d <- gaps[gaps$prior == a, ]
  cat(sprintf("  %-6s r_G %.2f, h2 %.2f\n", a, within_rank(d, "r_gap"), within_rank(d, "h2_gap")))
}
gap_table <- merge(unique(rows[c("case", "varied", "h2", "N", "K", "integration")]),
                   aggregate(cbind(default_error, r_gap, h2_gap) ~ case + prior, gaps, stats::median))
write.csv(gap_table[order(gap_table$prior, gap_table$case), ],
          file.path(dir, "prior_limits_gaps.csv"), row.names = FALSE)

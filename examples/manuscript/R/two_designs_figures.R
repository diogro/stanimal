# Figures with both simulation designs side by side.
#   shared:  G and E each have a size axis (R/results, --design shared)
#   G only:  G has a size axis and E is an unstructured LKJ(2) draw
#            (R/results/size_in_G_only, --design G_only)
# The size and shape scores of the second figure are in prior_limits_scores.csv of each folder.
# Run from the manuscript root:
#   Rscript R/two_designs_figures.R
# Writes R/figures/{size_shape,prior_limits}_two_designs.pdf
suppressMessages({library(ggplot2); library(patchwork)})
out <- "R/figures/"
# Drawn close to the printed width, so the font sizes are nearly those of the page.
width <- 7
text <- theme(axis.text = element_text(size = 9, colour = "black"), axis.title = element_text(size = 9.5),
              legend.text = element_text(size = 9.5),
              plot.tag = element_text(size = 12, face = "bold"), legend.margin = margin(0, 0, 0, 0),
              legend.key.spacing.x = unit(8, "pt"), panel.spacing = unit(4, "pt"), plot.margin = margin(2, 4, 2, 2))
dirs <- c("shared size" = "R/results/",
          "size in G only" = "R/results/size_in_G_only/")
both <- function(read) do.call(rbind, lapply(names(dirs), function(d)
  data.frame(read(dirs[[d]]), design = factor(d, names(dirs)))))

## Size and shape -----------------------------------------------------------------
keep <- c("level", "rep", "arm", "G_relative_mse", "abs_rG_mean_true", "abs_rG_mean_est",
          "corrG_coverage", "G_ess_per_kgrad")
rows <- both(function(dir) do.call(rbind, Map(function(s, n)
  data.frame(read.csv(paste0(dir, "size_shape_mixing", s, ".csv"))[keep], N = n),
  c("", "_n1200", "_n2400"), c(600, 1200, 2400))))
arms <- c(raw = "default", "raw traits" = "LKJ on the traits", "raw size" = "size prior",
          "raw factor M3" = "three factors", ss = "size and shape scores")
colours <- setNames(c("#B2182B", "#4D4D4D", "#1B7837", "#E08214", "#762A83"), arms)
shapes <- setNames(c(16, 15, 17, 6, 1), arms)
rows <- rows[rows$arm %in% names(arms), ]
rows$arm <- factor(arms[rows$arm], arms)
rows$design <- factor(rows$design, names(dirs), c("size axis in G and E", "size axis in G only"))
rows$condition <- factor(sprintf("%.1f\n%s", rows$level, format(rows$N, big.mark = ",", trim = TRUE)),
                         c("0.2\n600", "0.6\n600", "0.6\n1,200", "0.6\n2,400"))
rows$r_ratio <- rows$abs_rG_mean_est / rows$abs_rG_mean_true
dodge <- position_dodge(0.75)
panel <- function(y, label, log = FALSE, line = NULL) {
  p <- ggplot(rows, aes(condition, .data[[y]], colour = arm)) +
    geom_hline(yintercept = line, linetype = 2) +
    geom_point(aes(group = arm), shape = 16, size = 0.6, alpha = 0.35, show.legend = FALSE,
               position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75, seed = 1)) +
    stat_summary(aes(shape = arm), fun = stats::median, geom = "point", size = 2.1, position = dodge) +
    facet_grid(cols = vars(design))
  if (log) p + scale_y_log10() + labs(y = label) else p + labs(y = label)
}
cover <- aggregate(corrG_coverage ~ condition + arm + design, rows, mean)
c_panel <- ggplot(cover, aes(condition, 100 * corrG_coverage, colour = arm, shape = arm)) +
  geom_hline(yintercept = 95, linetype = 2) + geom_point(position = dodge, size = 2.1) +
  facet_grid(cols = vars(design)) + coord_cartesian(ylim = c(0, 100)) +
  labs(y = "coverage of\ncorrelations (%)")
style <- list(scale_colour_manual(values = colours), scale_shape_manual(values = shapes),
              theme_bw(), labs(colour = NULL, shape = NULL, x = NULL),
              theme(panel.grid.major.x = element_blank(), strip.text = element_text(size = 9.5)))
no_strip <- theme(strip.text = element_blank(), strip.background = element_blank())
no_x <- theme(axis.text.x = element_blank())
figure <- (panel("G_relative_mse", "relative\nMSE of G", TRUE) + style + no_x) /
  (panel("r_ratio", "mean |r| of G,\nestimate / truth", line = 1) + style + no_strip + no_x) /
  (c_panel + style + no_strip + no_x) /
  (panel("G_ess_per_kgrad", "ESS of G per\n1,000 gradients", TRUE) + style + no_strip +
     labs(x = "integration, individuals")) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "bottom") & text &
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
ggsave(paste0(out, "size_shape_two_designs.pdf"), figure, width = width, height = 6.8)

## Where each prior fails ---------------------------------------------------------
rows <- both(function(dir) read.csv(paste0(dir, "prior_limits.csv")))
scores <- lapply(unname(dirs), function(dir) read.csv(paste0(dir, "prior_limits_scores.csv")))
# the opposed conditions have the same data in both designs and may be fitted once
if (!any(scores[[1]]$varied == "opposed")) scores[[1]] <- rbind(scores[[1]], scores[[2]][scores[[2]]$varied == "opposed", ])
scores <- do.call(rbind, Map(function(s, d) data.frame(s, design = factor(d, names(dirs))),
                             scores, names(dirs)))
rows[setdiff(names(scores), names(rows))] <- NA
rows <- rbind(rows, scores[names(rows)])
rows$flagged <- rows$axis_gap_low > 0 | rows$axis_gap_high < 0

arms_all <- c(default = "default", traits = "LKJ on the traits", size = "size prior",
              ss = "size and shape scores", iw_half = "inverse-Wishart, V = I/2",
              iw_small = "inverse-Wishart, V = 0.02 I")
colours_all <- setNames(c("#B2182B", "#4D4D4D", "#1B7837", "#762A83", "#2166AC", "#67A9CF"), arms_all)
shapes_all <- setNames(c(16, 15, 17, 1, 18, 5), arms_all)
rows$prior <- factor(arms_all[rows$arm], arms_all)

panels <- c(h2 = "heritability", N = "individuals", K = "traits", integration = "integration")
varied <- do.call(rbind, lapply(names(panels), function(v) {
  sub <- rows[rows$varied %in% c("reference", v), ]
  data.frame(sub, panel = panels[[v]], order = sub[[v]],
             label = format(sub[[v]], big.mark = ",", trim = TRUE, drop0trailing = TRUE))
}))
hard <- rows[rows$varied %in% c("weak", "opposed", "modules"), ]
hard <- data.frame(hard, panel = ifelse(hard$varied == "weak", "N = 150", hard$varied),
  order = 10 * hard$K + hard$h2,
  label = ifelse(hard$varied == "weak", sprintf("%g, K=%d", hard$h2, hard$K), sprintf("%g", hard$h2)))
d_all <- rbind(varied, hard)
d_all$panel <- factor(d_all$panel, c(unname(panels), "N = 150", "opposed", "modules"))
keys <- unique(d_all[order(d_all$panel, d_all$order), c("panel", "label")])
d_all$x <- factor(paste(d_all$panel, d_all$label, sep = "|"), paste(keys$panel, keys$label, sep = "|"))

make_prior_limits_grid <- function(dat, line_panels, dodge_w = 0.55) {
  dat <- droplevels(dat)
  arms_use <- levels(dat$prior)
  mse_lim <- range(dat$G_mse, na.rm = TRUE)
  slope_lim <- c(0, max(1.5, max(dat$r_slope, na.rm = TRUE)))
  row_plot <- function(q, design, label, log, first, last) {
    sub <- dat[dat$design == design, ]
    m <- aggregate(sub[[q]], sub[c("panel", "x", "prior")],
                   function(v) if (all(is.na(v))) rep(NA_real_, 3) else stats::quantile(v, c(.25, .5, .75), na.rm = TRUE))
    m <- data.frame(m[1:3], low = m[[4]][, 1], mid = m[[4]][, 2], high = m[[4]][, 3])
    m_line <- m[m$panel %in% line_panels, ]
    p <- ggplot(m, aes(x, mid, colour = prior, shape = prior)) +
      geom_hline(yintercept = 1, linetype = 2, colour = "grey35") +
      geom_line(data = m_line, aes(group = prior), position = position_dodge(dodge_w),
                linewidth = 0.35, alpha = 0.35, na.rm = TRUE) +
      geom_linerange(aes(ymin = low, ymax = high), position = position_dodge(dodge_w),
                     alpha = 0.45, linewidth = 0.45, na.rm = TRUE) +
      geom_point(position = position_dodge(dodge_w), size = 1.75, na.rm = TRUE) +
      facet_grid(cols = vars(panel), scales = "free_x", space = "free_x") +
      scale_colour_manual(values = colours_all[arms_use]) +
      scale_shape_manual(values = shapes_all[arms_use]) +
      scale_x_discrete(labels = function(x) sub(".*\\|", "", x)) +
      labs(x = NULL, y = label, colour = NULL, shape = NULL) + theme_bw() +
      theme(panel.grid.major.x = element_blank(), strip.text = element_text(size = 9), strip.clip = "off")
    if (log) {
      p <- p + scale_y_log10(limits = mse_lim, breaks = c(0.01, 0.1, 1, 10, 100),
                             labels = c("0.01", "0.1", "1", "10", "100"))
    } else {
      p <- p + coord_cartesian(ylim = c(0, 1.5)) + scale_y_continuous(breaks = c(0, 0.5, 1, 1.5))
    }
    if (!first) p <- p + no_strip
    if (!last) p <- p + no_x
    p
  }
  g <- names(dirs)
  fig <- row_plot("G_mse", g[1], "MSE of G,\nshared size", TRUE, TRUE, FALSE) /
    row_plot("G_mse", g[2], "MSE of G,\nsize in G only", TRUE, FALSE, FALSE) /
    row_plot("r_slope", g[1], "slope of r,\nshared size", FALSE, FALSE, FALSE) /
    row_plot("r_slope", g[2], "slope of r,\nsize in G only", FALSE, FALSE, TRUE) +
    plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "pt")) & text &
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
  fig[[4]] <- fig[[4]] + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
  fig
}

# Main Figure 2: 5 core conditions x 5 models (Option 2)
d_main <- d_all[d_all$panel %in% c("heritability", "individuals", "traits", "N = 150", "opposed") &
                d_all$arm != "iw_small", ]
fig_main <- make_prior_limits_grid(d_main, c("heritability", "individuals", "traits"), dodge_w = 0.55)
ggsave(paste0(out, "prior_limits_two_designs.pdf"), fig_main, width = width, height = 6.3)

# SI companion 1: size-vs-shape heritability diagnostic across all 7 conditions
f <- d_all[!is.na(d_all$flagged), ]
f <- aggregate(flagged ~ panel + x + design, f, mean)
fig_diag <- ggplot(f, aes(x, 100 * flagged, fill = design)) +
  geom_hline(yintercept = 5, linetype = 2, colour = "grey35") +
  geom_point(shape = 21, size = 2.2, position = position_dodge(0.5)) +
  facet_grid(cols = vars(panel), scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("white", "black")) +
  scale_x_discrete(labels = function(x) sub(".*\\|", "", x)) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 100)) +
  labs(x = NULL, y = "size and shape\ndiffer (%)", fill = NULL) + theme_bw() + text +
  theme(panel.grid.major.x = element_blank(), legend.position = "bottom",
        strip.text = element_text(size = 8.5), strip.clip = "off",
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(paste0(out, "prior_limits_diagnostic.pdf"), fig_diag, width = width, height = 2.9)

# SI companion 2: integration and modules conditions with all 6 models (including V = 0.02 I)
d_extra <- d_all[d_all$panel %in% c("integration", "modules"), ]
fig_extra <- make_prior_limits_grid(d_extra, c("integration"), dodge_w = 0.65)
ggsave(paste0(out, "prior_limits_extra.pdf"), fig_extra, width = 6.8, height = 6.1)

# Figures and tables for the opossum comparison
#
# Reads the fits cached by R/opossum.R (and the size-shape fit, back-transformed
# to the traits, and the two size-prior fits exported by R/opossum_size_shape.R)
# and draws the genetic correlation matrices with the package's own
# plot_corr(), which fixes the scale to [-1, 1] so the six panels are directly
# comparable, plus a heritability figure and a table of the fit summaries.
#
# Run from the manuscript root, after R/opossum.R:
#   Rscript R/opossum_figures.R   (after R/opossum_size_shape.R)

cache_dir <- Sys.getenv("STANIMAL_MS_CACHE", path.expand("~/.cache/stanimal-manuscript"))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
library(stanimal)
library(ggplot2)
library(patchwork)

# The trait set is written by R/opossum.R, so the figures always describe the
# fit that is cached rather than a copy of the list kept in step by hand.
traits <- readLines("R/results/opossum12_traits.txt")

labels <- c(unstructured = "unstructured", "factor-M2" = "two factors",
            "factor-M3" = "three factors", "size-shape" = "size and shape",
            "size-prior" = "size prior",
            "shared-size-prior" = "shared size prior")
# The caches are lists holding the extracted draws, so what the figures work on
# is the draws object, not a fit handle.
fits <- lapply(names(labels), function(lab)
  readRDS(sprintf(file.path(cache_dir, "opossum12_%s.rds"), lab))$draws)
names(fits) <- names(labels)

## Genetic correlations, one panel per fit -----------------------------------
# plot_corr() returns a ggplot with the scale already fixed to [-1, 1], so the
# panels can be read against one another without further coaxing.

panels <- lapply(names(fits), function(lab) {
  M <- draws_mean(fits[[lab]], "corrG", traits = traits)
  plot_corr(M, paste0(labels[[lab]])) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7))
})

# The six panels share the fixed [-1, 1] scale, so one colour bar serves all.
corr_figure <- wrap_plots(panels, nrow = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom",
        legend.key.width = unit(1.6, "cm"))
ggsave("R/figures/opossum_corrG.pdf", corr_figure, width = 14.4, height = 10.4)
ggsave("R/figures/opossum_corrG.svg", corr_figure, width = 14.4, height = 10.4)

## Heritabilities -------------------------------------------------------------

# The factor models always put the beta prior on h2, so the unstructured panel
# uses the fit with parametrization = "h2" to put those three on the same
# prior, which the two size-prior fits also use. The size-shape fit has
# half-normal scales on the size-shape axes, so its h2 prior is not the same
# one.
h2_labels <- c("unstructured-h2" = "unstructured",
               "factor-M2" = "two factors", "factor-M3" = "three factors",
               "size-shape" = "size and shape", "size-prior" = "size prior",
               "shared-size-prior" = "shared size prior")
h2_fits <- fits[c("factor-M2", "factor-M3", "size-shape", "size-prior",
                  "shared-size-prior")]
h2_fits[["unstructured-h2"]] <-
  readRDS(file.path(cache_dir, "opossum12_unstructured-h2.rds"))$draws
h2_fits <- h2_fits[names(h2_labels)]

h2_rows <- lapply(names(h2_fits), function(lab) {
  d <- posterior::as_draws_matrix(
    posterior::subset_draws(h2_fits[[lab]], variable = "h2"))
  data.frame(fit = h2_labels[[lab]], trait = factor(traits, levels = traits),
             mean = colMeans(d),
             low = apply(d, 2, stats::quantile, 0.025, names = FALSE),
             high = apply(d, 2, stats::quantile, 0.975, names = FALSE))
})
h2_all <- do.call(rbind, h2_rows)
h2_all$fit <- factor(h2_all$fit, levels = h2_labels)
write.csv(h2_all, "R/results/opossum12_h2.csv", row.names = FALSE)

h2_figure <- ggplot(h2_all, aes(x = mean, y = trait, colour = fit)) +
  geom_pointrange(aes(xmin = low, xmax = high),
                  position = position_dodge(width = 0.7), size = 0.25) +
  labs(x = expression(heritability~italic(h)^2), y = NULL, colour = NULL) +
  theme_bw() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))
ggsave("R/figures/opossum_h2.pdf", h2_figure, width = 6.4,
       height = 0.32 * length(traits) + 2.4)
ggsave("R/figures/opossum_h2.svg", h2_figure, width = 6.4,
       height = 0.32 * length(traits) + 2.4)

## Table -----------------------------------------------------------------------

# The genetic correlations are summarised over draws rather than from the
# posterior mean matrix. Correlations of a posterior mean matrix are not the
# mean correlations, because entries of opposite sign cancel: the mean matrix
# gives a mean absolute corrG of 0.098 for the unstructured fit where the draws
# give 0.185. "Resolved" counts the pairs whose 95% interval excludes zero,
# which is what the two structures disagree about.
corrG_summary <- function(fit, traits) {
  a <- fit_draws(fit)[["corrG"]]
  iu <- upper.tri(diag(length(traits)))
  lo <- apply(a, c(1, 2), stats::quantile, 0.025)
  hi <- apply(a, c(1, 2), stats::quantile, 0.975)
  c(mean_abs = mean(apply(a, 3, function(m) mean(abs(m[iu])))),
    resolved = sum((lo[iu] > 0) | (hi[iu] < 0)))
}

summary_table <- rbind(read.csv("R/results/opossum12_fits.csv"),
                       read.csv("R/results/opossum12_ss_fits.csv"))
# the sensitivity fit (unstructured-lkj1) is in the CSV for the record but not
# part of this comparison
summary_table <- summary_table[summary_table$fit %in% names(labels), ]
cs <- lapply(fits, corrG_summary, traits = traits)
summary_table$corrG_mean_abs <- vapply(names(fits), function(l)
  cs[[l]][["mean_abs"]], 0)
summary_table$resolved <- vapply(names(fits), function(l)
  cs[[l]][["resolved"]], 0)
summary_table$h2 <- sprintf("%.3f [%.3f, %.3f]", summary_table$h2_mean,
                            summary_table$h2_min, summary_table$h2_max)
summary_table$communality <- ifelse(is.na(summary_table$communality), "--",
                                    sprintf("%.3f", summary_table$communality))
summary_table <- summary_table[, c("fit", "h2", "corrG_mean_abs", "resolved",
                                   "communality", "elpd", "min_ess", "max_rhat",
                                   "treedepth")]
names(summary_table) <- c("fit", "h2", "mean |corrG|", "pairs resolved",
                          "communality", "elpd", "min ESS", "max Rhat",
                          "treedepth")
print(summary_table, row.names = FALSE, digits = 3)
write.csv(summary_table, "R/results/opossum12_table.csv", row.names = FALSE)

cat("\nWrote R/figures/opossum_corrG.{pdf,svg}, R/figures/opossum_h2.{pdf,svg}",
    "and R/results/opossum12_table.csv\n")

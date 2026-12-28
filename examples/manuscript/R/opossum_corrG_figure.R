# Posterior mean genetic correlations of the opossum fits, drawn with the
# package's plot_corr(), one panel per fit on the common [-1, 1] scale.
# Reads R/results/opossum12_corrG_means.csv, which R/opossum_figures.R writes
# from the cached fits, so it runs without them.
#   Rscript R/opossum_corrG_figure.R
# Drawn close to the printed width, so the font sizes are nearly those of the page.
suppressMessages({
  library(stanimal)
  library(ggplot2)
  library(patchwork)
})

d <- read.csv("R/results/opossum12_corrG_means.csv")
traits <- readLines("R/results/opossum12_traits.txt")
traits <- traits[nzchar(traits)]

panels <- c(unstructured = "A  default",
            "unstructured-traits" = "B  LKJ on the traits",
            "factor-M2" = "C  two factors",
            "factor-M3" = "D  three factors",
            "size-shape" = "E  size and shape scores",
            "size-prior" = "F  size prior")

make_matrix <- function(lab) {
  sub <- d[d$fit == lab, ]
  M <- matrix(NA_real_, length(traits), length(traits),
              dimnames = list(traits, traits))
  M[cbind(match(sub$row, traits), match(sub$column, traits))] <- sub$mean
  M
}

plots <- lapply(seq_along(panels), function(i) {
  lab <- names(panels)[i]
  p <- plot_corr(make_matrix(lab), panels[[lab]]) +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL, fill = "genetic correlation") +
    theme(plot.title = element_text(size = 10.5, hjust = 0),
          axis.text = element_text(size = 8.5, colour = "black"),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  if (i <= 3) p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  if (!(i %in% c(1, 4))) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  p
})

figure <- wrap_plots(plots, nrow = 2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.key.width = unit(1.3, "cm"),
        legend.key.height = unit(0.3, "cm"),
        legend.title = element_text(size = 10, vjust = 1),
        legend.text = element_text(size = 9))

for (type in c("pdf", "svg"))
  ggsave(paste0("R/figures/opossum_corrG.", type), figure, width = 7, height = 5.9)

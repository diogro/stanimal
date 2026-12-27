# Posterior mean genetic correlations of the opossum fits, one panel per fit, on a
# common scale fixed to [-1, 1]. Reads R/results/opossum12_corrG_means.csv, which
# R/opossum_figures.R writes from the cached fits, so it runs without them.
#   Rscript R/opossum_corrG_figure.R
# Drawn close to the printed width, so the font sizes are nearly those of the page.
suppressMessages(library(ggplot2))
d <- read.csv("R/results/opossum12_corrG_means.csv")
traits <- readLines("R/results/opossum12_traits.txt"); traits <- traits[nzchar(traits)]
panels <- c(unstructured = "A  default", "unstructured-traits" = "B  LKJ on the traits",
            "factor-M2" = "C  two factors", "factor-M3" = "D  three factors",
            "size-shape" = "E  size and shape scores", "size-prior" = "F  size prior")
d$panel <- factor(panels[d$fit], panels)
d$row <- factor(d$row, rev(traits)); d$column <- factor(d$column, traits)
rdbu <- c("#67001F", "#B2182B", "#D6604D", "#F4A582", "#FDDBC7", "#F7F7F7", "#D1E5F0",
          "#92C5DE", "#4393C3", "#2166AC", "#053061")
figure <- ggplot(d, aes(column, row, fill = mean)) + geom_tile() +
  facet_wrap(vars(panel), nrow = 2) + coord_fixed(expand = FALSE) +
  scale_fill_gradientn(colours = rdbu, limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
  labs(x = NULL, y = NULL, fill = "genetic correlation") + theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", legend.key.width = unit(1.3, "cm"), legend.key.height = unit(0.3, "cm"),
        legend.title = element_text(size = 10, vjust = 1), legend.text = element_text(size = 9),
        panel.grid = element_blank(), strip.text = element_text(size = 11, hjust = 0),
        axis.text = element_text(size = 8.5, colour = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
for (type in c("pdf", "svg"))
  ggsave(paste0("R/figures/opossum_corrG.", type), figure, width = 7, height = 6.1)

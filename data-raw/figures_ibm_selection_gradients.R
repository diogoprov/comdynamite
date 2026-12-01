# Figure of block L, item (v): selection gradients estimated from the realised fitness of
# individuals in simulate_individuals(), from data-raw/ibm_selection_gradients.rds (written by
# data-raw/ibm_selection_gradients.R). The figure goes to
# vignettes/articles/ibm_selection_recovery.png.

library(ggplot2)
in_file <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(in_file)) in_file <- "data-raw/ibm_selection_gradients.rds"
res <- readRDS(in_file)$results
res <- res[res$n %in% c(25, 200), ]
res$mode <- factor(res$mode, c("survival", "fecundity"),
                   c("Selection on survival", "Selection on fecundity"))
res$n <- factor(paste(res$n, "individuals"), c("25 individuals", "200 individuals"))
p <- ggplot(res, aes(beta_c, beta)) +
  geom_point(alpha = 0.15, size = 0.6, colour = "#0072B2") +
  geom_abline(colour = "#D55E00", linewidth = 0.6) +
  facet_grid(n ~ mode) +
  coord_cartesian(ylim = c(-0.6, 0.6)) +
  labs(x = expression("Gradient of the fitness function of the engine (" * beta[c] * ")"),
       y = expression("Gradient from realised fitness (" * beta * ")")) +
  theme_minimal(base_size = 11)
ggsave(file.path(Sys.getenv("FIG_DIR", "vignettes/articles"), "ibm_selection_recovery.png"), p,
       width = 8, height = 6, dpi = as.numeric(Sys.getenv("FIG_DPI", "120")), bg = "white")

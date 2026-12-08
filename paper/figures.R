# Figures of the comdynamite preprint (eco-evolutionary engine, version 0.9.0). Run from the
# package root:
#   Rscript paper/figures.R
# Figure 1 is drawn here. Figures 3 and 4 assemble panels that the scripts of the articles of the
# package website draw (data-raw/figures_leibold2019.R, figures_urban2009.R, figures_hajian2026.R
# from the saved replications, and animation_quantgen.R, which reruns its single simulations with
# fixed seeds); here they are drawn again at 300 dpi into paper/figures/panels/. Figure 2 is the
# nesting map of data-raw/figure_nesting_map.R, included directly from vignettes/articles/.
library(ggplot2)
library(magick)

okabe <- c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7", "#999999")
dir.create("paper/figures", showWarnings = FALSE)

# Figure 1: structure of the eco-evolutionary engine ----------------------------------------
boxes <- data.frame(
  x = c(1.4, 4.2, 7.0, 1.4, 4.2, 7.0),
  y = c(3.9, 3.9, 3.9, 1.3, 1.3, 1.3),
  title = c("Landscape and time", "Ecological dynamics", "Quantitative genetics",
            "Inference", "Outputs", "Speciation"),
  body = c("sites, kernels, env axes\nenv_over_time(), env_pulse()\ndispersal_time, kernels",
           "growth by niche match\ncompetition, dispersal\ndemographic drift\n(Thompson et al. 2020)",
           "genetic mean per population\nselection, drift (Ne), gene flow\nfounders, plasticity, G or G(t)\n(Lande 1976, 1979)",
           "abc_choose(), abc_fit()\nabc_recovery(), abc_ppc()",
           "abundances, genetic means\nfull and reconstructed trees\nhistory of ranges\nmaladaptation(), persistence()",
           "point, fission, geographic,\necological modes\nprotracted completion\n(Hubert et al. 2015)"),
  fill = c("land", "eco", "gen", "inf", "out", "spe")
)
arr <- data.frame(x = c(2.6, 5.4, 7.0, 5.8, 3.0),
                  y = c(3.9, 4.0, 3.3, 1.3, 1.3),
                  xend = c(3.0, 5.8, 7.0, 5.4, 2.6),
                  yend = c(3.9, 4.0, 1.9, 1.3, 1.3))
fig1 <- ggplot() +
  geom_segment(data = arr, aes(x, y, xend = xend, yend = yend),
               arrow = arrow(length = unit(2.2, "mm"), type = "closed"), colour = "grey35") +
  geom_segment(aes(x = 5.4, y = 3.8, xend = 5.8, yend = 3.8),
               arrow = arrow(length = unit(2.2, "mm"), type = "closed", ends = "first"),
               colour = "grey35") +
  geom_curve(aes(x = 4.2, y = 3.3, xend = 4.2, yend = 1.9), curvature = 0,
             arrow = arrow(length = unit(2.2, "mm"), type = "closed"), colour = "grey35") +
  geom_tile(data = boxes, aes(x, y, fill = fill), width = 2.4, height = 1.2,
            colour = "grey30", alpha = 0.35) +
  geom_text(data = boxes, aes(x, y + 0.45, label = title), fontface = "bold", size = 3.3) +
  geom_text(data = boxes, aes(x, y - 0.12, label = body), size = 2.4, lineheight = 0.95) +
  annotate("text", x = 5.6, y = 4.75, size = 2.3, fontface = "italic", colour = okabe[4],
           label = "phenotype vs environment;\nimmigrants, founders, Ne") +
  annotate("text", x = 7.12, y = 2.6, size = 2.3, fontface = "italic", colour = okabe[4],
           hjust = 0, label = "divergence\nof populations") +
  annotate("text", x = 4.32, y = 2.6, size = 2.3, fontface = "italic", colour = okabe[4],
           hjust = 0, label = "records") +
  scale_fill_manual(values = c(land = okabe[7], eco = okabe[2], gen = okabe[3],
                               spe = okabe[1], out = okabe[5], inf = okabe[6]), guide = "none") +
  coord_cartesian(xlim = c(-0.05, 8.45), ylim = c(0.5, 5.0), expand = FALSE) +
  theme_void()
ggsave("paper/figures/fig1_model.png", fig1, width = 7.5, height = 4.3, dpi = 300, bg = "white")

# Panels drawn again at 300 dpi by the article scripts --------------------------------------
panels <- "paper/figures/panels"
dir.create(panels, showWarnings = FALSE)
env <- c(FIG_DIR = panels, FIG_DPI = "300", FIG_ONLY = "true")
for (script in c("figures_leibold2019.R", "figures_urban2009.R", "figures_hajian2026.R",
                 "animation_quantgen.R")) {
  status <- system2("Rscript", file.path("data-raw", script), env = paste0(names(env), "=", env),
                    stdout = FALSE)
  if (status != 0) stop(script, " failed")
}

# a letter in the top-left corner of each panel
panel <- function(file, letter, width = 2700) {
  img <- image_scale(image_read(file.path(panels, file)), as.character(width))
  img <- image_border(img, "white", "0x80", operator = "copy")
  image_annotate(img, letter, size = 90, weight = 700, gravity = "northwest",
                 location = "+12+0")
}

# Figure 3: replications --------------------------------------------------------------------
fig3 <- image_append(c(panel("leibold_signatures.png", "(a)"),
                       panel("urban_delay.png", "(b)"),
                       panel("hajian_comparison.png", "(c)")), stack = TRUE)
image_write(fig3, "paper/figures/fig3_replications.png", density = 300)

# Figure 4: local adaptation along a gradient and evolutionary rescue -----------------------
fig4 <- image_append(c(panel("quantgen_gradient.png", "(a)", width = 3000),
                       panel("quantgen_rescue.png", "(b)", width = 2250)), stack = TRUE)
image_write(fig4, "paper/figures/fig4_ranges.png", density = 300)

# ==============================================================================================
# Version 2 of the manuscript (JBI, two case studies). Run only this block with
#   Rscript -e 'source(textConnection(readLines("paper/figures.R")[-(1:86)]))'
# or the whole file. Reads saved results only; nothing is simulated.
# v2 Figure 2: recovery of parameters in simulated data (data-raw/abc_genetic_variance.rds) ----
library(ggplot2)
library(patchwork)
okabe <- c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7", "#999999")
gv <- readRDS("data-raw/abc_genetic_variance.rds")$summary
labels_par <- c(log_G = "log10 G", log_dispersal = "log10 emigration", sigma = "Niche breadth",
                log_ne_ratio = "log10 Ne/N", competition = "Competition", log_VE = "log10 VE")
gv$parameter <- factor(labels_par[gv$parameter], levels = rev(labels_par))
gv$view <- factor(gv$view, levels = c("community", "species", "populations"),
                  labels = c("Abundances", "+ species mean trait", "+ population means"))
gv$environment <- factor(gv$environment, levels = c("static", "warming"),
                         labels = c("Static", "Warming"))
fig2v2 <- ggplot(gv, aes(pmax(r2, -0.1), parameter, colour = view)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_point(size = 2.4, position = position_dodge(width = 0.6)) +
  facet_wrap(~environment) +
  scale_colour_manual(values = okabe[c(7, 2, 5)], name = NULL) +
  scale_x_continuous(limits = c(-0.1, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = expression(italic(R)^2~"between estimate and truth (200 pseudo-observations)"),
       y = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave("paper/figures/v2_fig2_recovery.png", fig2v2, width = 7, height = 3.8, dpi = 300,
       bg = "white")

# v2 Figure 3: pond amphibians of Brie (data-raw/application_jeliazkov2014.rds) --------------
br <- readRDS("data-raw/application_jeliazkov2014.rds")
cf <- br$choice$confusion
cf <- as.data.frame(as.table(cf / rowSums(cf)))
names(cf) <- c("true", "chosen", "share")
pa <- ggplot(cf, aes(chosen, true, fill = share)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", share)), size = 3) +
  scale_fill_gradient(low = "white", high = okabe[5], limits = c(0, 1), guide = "none") +
  labs(x = "Model chosen", y = "True model", title = "(a) Model choice in simulated data") +
  theme_minimal(base_size = 10)
pp <- do.call(rbind, lapply(c("sorting", "adaptation"), function(m) {
  d <- attr(br$ppc[[m]], "draws")
  rbind(data.frame(model = m, statistic = "Distance decay (r)", value = d$decay),
        data.frame(model = m, statistic = "Share of the most abundant species",
                   value = d$max_share))
}))
obs <- data.frame(statistic = c("Distance decay (r)", "Share of the most abundant species"),
                  value = br$observed[c("decay", "max_share")])
pb <- ggplot(pp, aes(value, fill = model)) +
  geom_density(alpha = 0.5, colour = NA) +
  geom_vline(data = obs, aes(xintercept = value), linewidth = 0.8) +
  facet_wrap(~statistic, scales = "free") +
  scale_fill_manual(values = okabe[c(1, 3)], name = "Model") +
  labs(x = "Statistic held out of the fit", y = "Posterior predictive density",
       title = "(b) Posterior predictive check") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
fig3v2 <- pa + pb + plot_layout(widths = c(1, 1.6))
ggsave("paper/figures/v2_fig3_brie.png", fig3v2, width = 8, height = 3.6, dpi = 300,
       bg = "white")

# v2 Figure 4: frogs of the Atlantic Forest of Sao Paulo (data-raw/benicio_unified*.rds) -----
s0a <- readRDS("data-raw/benicio_unified_stage0.rds")
s0b <- readRDS("data-raw/benicio_unified_stage0b.rds")
s1 <- readRDS("data-raw/benicio_unified_stage1.rds")
marg <- rbind(data.frame(version = "Constant rates (0a)", factor = names(s0a$marginal),
                         error = s0a$marginal),
              data.frame(version = "Hidden rate classes (0b)", factor = names(s0b$marginal),
                         error = s0b$marginal))
marg$factor <- factor(marg$factor, levels = c("rate", "history", "filter"),
                      labels = c("Speciation rate\nby region", "Coastal origin,\nasymmetric dispersal",
                                 "Inland filter"))
p4a <- ggplot(marg, aes(factor, error, fill = version)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65) +
  geom_hline(yintercept = 0.2, linetype = 2) +
  geom_hline(yintercept = 0.5, linetype = 3, colour = "grey50") +
  scale_fill_manual(values = okabe[c(7, 5)], name = NULL) +
  labs(x = NULL, y = "Out-of-sample error", title = "(a) What the design separates") +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
ch <- s1$chosen
ch$p_fast <- ifelse(ch$model == "fast", ch$probability, 1 - ch$probability)
ch$tree <- c(pyron = "Pyron tree", feng = "Feng tree")[ch$tree]
p4b <- ggplot(ch, aes(tree, p_fast)) +
  geom_col(width = 0.5, fill = okabe[5]) +
  geom_hline(yintercept = 0.5, linetype = 3, colour = "grey50") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "Posterior probability of\nfaster speciation on the coast",
       title = "(b) Restricted inference") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank())
band <- s1$ppc$band
real <- s1$observed$pyron[colnames(band)]
pos <- (real - band[1, ]) / (band[2, ] - band[1, ])
pc <- data.frame(statistic = colnames(band), position = pos,
                 outside = colnames(band) %in% s1$ppc$outside)
pc$statistic <- factor(pc$statistic, levels = pc$statistic[order(pc$position)])
p4c <- ggplot(pc, aes(pmin(pmax(position, -1.5), 2.5), statistic, colour = outside)) +
  annotate("rect", xmin = 0, xmax = 1, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_point(size = 1.6) +
  scale_colour_manual(values = c(`FALSE` = "grey30", `TRUE` = okabe[4]), guide = "none") +
  labs(x = "Observed value within the 5-95% predictive range\n(0 = 5%, 1 = 95%; truncated)",
       y = NULL, title = "(c) Posterior predictive check") +
  theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank())
fig4v2 <- (p4a / p4b) | p4c
fig4v2 <- fig4v2 + plot_layout(widths = c(1, 1.1))
ggsave("paper/figures/v2_fig4_benicio.png", fig4v2, width = 8, height = 6.5, dpi = 300,
       bg = "white")

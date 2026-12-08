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


# v2 Figure 1: workflow of comdynamite with example outputs and the hex sticker ---------------
# Replaces Table 1 and fig1_model.png in v2. Needs devtools (load_all), ragg and png. The simulate, observe and summarise thumbnails come
# from one small run of simulate_evolving_metacommunity() made here (seed fixed); the infer
# thumbnails read saved results (abc_genetic_variance.rds, application_jeliazkov2014.rds).
devtools::load_all(quiet = TRUE)
library(ggplot2)
library(grid)

# Palette of the hex sticker
hx <- c(dark = "#264653", gold = "#E9C46A", coral = "#E76F51", teal = "#2A9D8F",
        orange = "#F4A261", maroon = "#7A2235", cream = "#FBF3E4")

# 1. Example simulation: one ancestor on a 10 x 10 grid, fission speciation, evolving optima
set.seed(1) # gave 12 species in the search of settings
land <- landscape_grid(10, env_bandwidth = 3, disp_scale = 0.7)
ancestor <- data.frame(optimum = 50, sigma = 10, r_max = 5, row.names = "sp1")
sim <- simulate_evolving_metacommunity(
  land, ancestor, dispersal = 0.005, n_steps = 2000,
  speciation = speciation_control("fission", rate = 0.001, partition = "spatial"),
  evolution = evolution_control(genetic_var = 10, ne_ratio = 0.5))
spp <- colnames(sim$abundance)
sp_col <- setNames(grDevices::hcl.colors(length(spp), "Temps"), spp)

thumb <- theme_minimal(base_size = 5.5) +
  theme(panel.grid = element_blank(), axis.text = element_blank(),
        axis.title = element_text(size = 5.5, colour = "grey25"),
        plot.margin = margin(1, 1, 1, 1), legend.position = "none",
        panel.border = element_rect(fill = NA, colour = "grey70", linewidth = 0.3))

# Map: dominant species in each site, with the environment as the size of the gradient shading
xy <- sim$landscape$coords %||% land$coords
dom <- spp[apply(sim$abundance, 1, which.max)]
dom[rowSums(sim$abundance) == 0] <- NA
map_df <- data.frame(x = xy[[1]], y = xy[[2]], dominant = dom, env = land$env)
p_map <- ggplot(map_df, aes(x, y, fill = dominant)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = sp_col, na.value = "grey90") +
  coord_equal() + labs(x = "Dominant species", y = NULL) + thumb +
  theme(panel.border = element_blank())

# Tree, tips coloured as in the map
tr <- sim$tree
grDevices::pdf(NULL)
ape::plot.phylo(tr, plot = TRUE)
pp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
grDevices::dev.off()
e <- tr$edge
seg_h <- data.frame(x = pp$xx[e[, 1]], xend = pp$xx[e[, 2]], y = pp$yy[e[, 2]],
                    yend = pp$yy[e[, 2]])
seg_v <- data.frame(x = pp$xx[e[, 1]], xend = pp$xx[e[, 1]], y = pp$yy[e[, 1]],
                    yend = pp$yy[e[, 2]])
tips <- data.frame(x = pp$xx[seq_along(tr$tip.label)], y = pp$yy[seq_along(tr$tip.label)],
                   sp = tr$tip.label)
p_tree <- ggplot() +
  geom_segment(data = rbind(seg_h, seg_v), aes(x, y, xend = xend, yend = yend),
               linewidth = 0.35, colour = "grey20") +
  geom_point(data = tips, aes(x, y, colour = sp), size = 1.3) +
  scale_colour_manual(values = sp_col) +
  labs(x = "Reconstructed tree", y = NULL) + thumb + theme(panel.border = element_blank())

# Observe: true presence against detection in three visits (individual detection 0.004)
set.seed(2)
obs <- observe_detection(mc_data(sim$abundance), detection = 0.004, visits = 3, record = "presence")
obs_ab <- obs$comm
sites <- order(rowSums(sim$abundance > 0), decreasing = TRUE)[1:14]
det <- expand.grid(site = seq_along(sites), sp = spp)
det$true <- as.vector(sim$abundance[sites, spp] > 0)
det$seen <- as.vector(as.matrix(obs_ab)[sites, spp] > 0)
det$state <- ifelse(!det$true, "absent", ifelse(det$seen, "detected", "missed"))
p_obs <- ggplot(det, aes(sp, site, fill = state)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = c(absent = "grey93", detected = unname(hx["teal"]),
                               missed = unname(hx["coral"]))) +
  labs(x = "Species", y = "Sites") + thumb + theme(panel.border = element_blank())

# Summarise: genetic mean of every population against the environment of its site
gm <- sim$genetic
pop <- data.frame(env = rep(land$env, ncol(gm)), z = as.vector(gm),
                  sp = rep(sim$lineage_species[colnames(gm)], each = nrow(gm)),
                  n = as.vector(sim$lineages %||% sim$abundance))
pop <- pop[!is.na(pop$z) & pop$n > 0, ]
p_sum <- ggplot(pop, aes(env, z, colour = sp)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 0.6, alpha = 0.8) +
  scale_colour_manual(values = sp_col) +
  labs(x = "Environment", y = "Genetic mean") + thumb

# Infer: recovery of log10 G from abundances alone, and a posterior predictive check
rec <- attr(readRDS("data-raw/abc_genetic_variance.rds")$recovery$static$community, "estimates")
rec <- rec[rec$parameter == "log_G", ]
p_rec <- ggplot(rec, aes(truth, estimate)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_linerange(aes(ymin = low, ymax = high), colour = hx["gold"], linewidth = 0.2, alpha = 0.6) +
  geom_point(size = 0.45, colour = hx["dark"]) +
  labs(x = "True G", y = "Estimate") + thumb
br <- readRDS("data-raw/application_jeliazkov2014.rds")
d_ppc <- attr(br$ppc$sorting, "draws")
p_ppc <- ggplot(d_ppc, aes(decay)) +
  geom_density(fill = hx["orange"], colour = NA, alpha = 0.8) +
  geom_vline(xintercept = br$observed[["decay"]], linewidth = 0.5, colour = hx["dark"]) +
  labs(x = "Predictive check", y = NULL) + thumb

# 2. Canvas helpers (npc of the whole figure)
box <- function(x0, y0, x1, y1, fill, col = NA, r = 0.012, lwd = 0.8) {
  grid.roundrect(x = x0, y = y0, width = x1 - x0, height = y1 - y0, just = c(0, 0),
                 r = unit(r, "snpc"), gp = gpar(fill = fill, col = col, lwd = lwd))
}
txt <- function(label, x, y, size = 7, col = "black", face = "plain", family = "sans",
                just = "centre", lh = 1.05) {
  grid.text(label, x, y, just = just,
            gp = gpar(fontsize = size, col = col, fontface = face, fontfamily = family,
                      lineheight = lh))
}
put <- function(p, x0, y0, x1, y1) {
  vp <- viewport(x = x0, y = y0, width = x1 - x0, height = y1 - y0, just = c(0, 0))
  print(p, vp = vp)
}
arrow_ <- function(x0, y0, x1, y1, col = hx["dark"], lwd = 1.6, curv = 0) {
  if (curv == 0) {
    grid.lines(c(x0, x1), c(y0, y1), gp = gpar(col = col, lwd = lwd, fill = col),
               arrow = arrow(length = unit(1.6, "mm"), type = "closed"))
  } else {
    grid.curve(x0, y0, x1, y1, curvature = curv, square = FALSE, ncp = 8,
               gp = gpar(col = col, lwd = lwd, fill = col),
               arrow = arrow(length = unit(1.6, "mm"), type = "closed"))
  }
}
column <- function(x0, x1, title, fill, funs, y_top = 0.97, y_bot = 0.22, fsize = 5.2) {
  box(x0, y_bot, x1, y_top, fill = hx["cream"], col = fill, lwd = 1.2)
  box(x0, y_top - 0.075, x1, y_top, fill = fill, col = fill, lwd = 1.2)
  txt(title, (x0 + x1) / 2, y_top - 0.038, size = 9, face = "bold", col = "white")
  txt(paste(funs, collapse = "\n"), x0 + 0.008, y_top - 0.095, size = fsize,
      family = "IBM Plex Mono", just = c(0, 1), lh = 1.15)
}

# 3. Draw
ragg::agg_png("paper/figures/v2_fig1_workflow.png", width = 180, height = 120, units = "mm",
              res = 300, background = "white")
grid.newpage()

# Hex sticker and the strap under it
logo <- png::readPNG("man/figures/logo.png")
grid.raster(logo, x = 0.076, y = 0.845, height = 0.25)
txt("one object, from\nscenario to inference", 0.075, 0.635, size = 6.5, face = "italic",
    col = hx["dark"])

# Real data enter at the summarise step
box(0.012, 0.25, 0.138, 0.57, fill = "white", col = hx["dark"], lwd = 0.8)
txt("Real data", 0.075, 0.545, size = 7.5, face = "bold", col = hx["dark"])
txt("surveys, traits,\ntrees, coordinates", 0.075, 0.48, size = 6, col = "grey20")
txt("as_mc_data()\nlandscape_points()\nas_herodotools()", 0.075, 0.355, size = 5.2,
    family = "IBM Plex Mono", lh = 1.2)

# Columns
cS <- c(0.155, 0.525); cO <- c(0.54, 0.67); cU <- c(0.685, 0.83); cI <- c(0.845, 0.99)
column(cS[1], cS[2], "1  Simulate", hx["maroon"], character(0))
column(cO[1], cO[2], "2  Observe", hx["coral"],
       c("observe_detection()", "sample_individuals()"))
column(cU[1], cU[2], "3  Summarise", hx["teal"],
       c("summary_stats()", "population_stats()", "dr_rates()", "node_test()"))
column(cI[1], cI[2], "4  Infer", hx["orange"],
       c("abc_table()", "abc_choose()", "abc_fit()", "abc_recovery()", "abc_calibrate()",
         "abc_sequential()", "abc_ppc()", "abc_cv()"))

# Engine inside Simulate: ecological dynamics <-> quantitative genetics
ey <- 0.80
box(0.165, ey, 0.330, ey + 0.075, fill = "white", col = hx["maroon"], lwd = 0.8)
txt("Ecological dynamics", 0.2475, ey + 0.051, size = 6.3, face = "bold")
txt("niche match, competition,\ndispersal, drift", 0.2475, ey + 0.020, size = 5.3, col = "grey25")
box(0.350, ey, 0.515, ey + 0.075, fill = "white", col = hx["maroon"], lwd = 0.8)
txt("Quantitative genetics", 0.4325, ey + 0.051, size = 6.3, face = "bold")
txt("selection, drift, gene flow,\nfounders, plasticity, speciation", 0.4325, ey + 0.020,
    size = 5.3, col = "grey25")
arrow_(0.331, ey + 0.050, 0.349, ey + 0.050, col = hx["maroon"], lwd = 1)
arrow_(0.349, ey + 0.025, 0.331, ey + 0.025, col = hx["maroon"], lwd = 1)
txt("simulate_metacommunity()\nsimulate_evolving_metacommunity()\nsimulate_individuals()\nrange_history()",
    0.170, ey - 0.012, size = 5.4, family = "IBM Plex Mono", just = c(0, 1), lh = 1.15)
txt("evolution_control()\nspeciation_control()\nenv_over_time()\nenv_pulse()",
    0.385, ey - 0.012, size = 5.4, family = "IBM Plex Mono", just = c(0, 1), lh = 1.15)
put(p_map, 0.165, 0.245, 0.335, 0.655)
put(p_tree, 0.345, 0.245, 0.515, 0.655)

# Thumbnails of the other steps
put(p_obs, cO[1] + 0.005, 0.245, cO[2] - 0.005, 0.78)
put(p_sum, cU[1] + 0.006, 0.245, cU[2] - 0.006, 0.76)
put(p_rec, cI[1] + 0.006, 0.45, cI[2] - 0.006, 0.66)
put(p_ppc, cI[1] + 0.006, 0.245, cI[2] - 0.006, 0.435)

# Flow between steps
for (a in list(c(cS[2], cO[1]), c(cO[2], cU[1]), c(cU[2], cI[1]))) {
  arrow_(a[1] + 0.002, 0.50, a[2] - 0.002, 0.50)
}
# Real data into Summarise, along the bottom
grid.lines(c(0.075, 0.075), c(0.25, 0.17), gp = gpar(col = hx["dark"], lwd = 1.6))
grid.lines(c(0.075, 0.757), c(0.17, 0.17), gp = gpar(col = hx["dark"], lwd = 1.6))
arrow_(0.757, 0.17, 0.757, 0.215)
txt("real data take the same statistics as simulations", 0.705, 0.188, size = 6.2, just = c(1, 0.5),
    face = "italic", col = hx["dark"])
# Recovery loop back to the design, under everything
grid.curve(0.92, 0.215, 0.25, 0.215, curvature = -0.2, square = FALSE, ncp = 10,
           gp = gpar(col = hx["gold"], lwd = 2.2, fill = hx["gold"]),
           arrow = arrow(length = unit(1.8, "mm"), type = "closed"))
txt("design before data", 0.585, 0.088, size = 7.5, face = "bold", col = hx["dark"])
txt("abc_recovery() measures on pseudo-observations what a design can estimate",
    0.585, 0.058, size = 6, col = hx["dark"])
grDevices::dev.off()

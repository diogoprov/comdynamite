# Figures and animation for the article "What the wright can and cannot tell", from
# data-raw/wright_identifiability.rds and data-raw/wright_gene_flow.rds (run those scripts
# first). Run from the package root; needs ggplot2, gganimate and gifski. Writes
# vignettes/articles/wright_magnitude.png, wright_association.png, wright_gene_flow.png and
# wright_maps.gif.
library(comdynamite)
library(ggplot2)
library(gganimate)
options(comdynamite.cite = FALSE)
base_theme <- theme_minimal(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(face = "bold"), legend.position = "bottom")
proc_cols <- c(null = "grey55", selection = "#D55E00", plasticity = "#0072B2",
               drift = "#009E73")
proc_labels <- c(null = "No divergence", selection = "Local selection",
                 plasticity = "Plasticity", drift = "Drift and founder effects")

ident <- readRDS("data-raw/wright_identifiability.rds")$results
ident$process <- factor(ident$process, names(proc_labels), proc_labels)
ident$kernel <- factor(ident$shape, c("exponential", "gaussian"),
                       c("Exponential kernel", "Gaussian kernel"))

# Figure 1: median phenotypic wright against the scale of the kernel
q <- stats::aggregate(ph_w_median ~ process + scale + kernel, ident, function(v)
  stats::quantile(v, c(0.25, 0.5, 0.75)))
q <- data.frame(q[1:3], q$ph_w_median)
names(q)[4:6] <- c("lo", "mid", "hi")
pd <- position_dodge(width = 0.25)
fig1 <- ggplot(q, aes(factor(scale), mid, colour = process, group = process)) +
  geom_line(position = pd, linewidth = 0.8) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = pd, size = 0.35) +
  facet_wrap(~kernel) +
  scale_colour_manual(values = unname(proc_cols), name = NULL) +
  labs(x = "Scale of the dispersal kernel (cells)",
       y = "Median phenotypic wright (SD per neighbourhood)") +
  base_theme
ggsave("vignettes/articles/wright_magnitude.png", fig1, width = 9.5, height = 4.6, dpi = 110)

# Figure 2: wright against the environmental association, one point per replicate
fig2 <- ggplot(ident[ident$process != proc_labels[["null"]], ],
               aes(ph_env_assoc, ph_w_median, colour = process)) +
  geom_point(alpha = 0.25, size = 0.9) +
  facet_wrap(~kernel) +
  scale_colour_manual(values = unname(proc_cols[-1]), name = NULL) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2))) +
  labs(x = "Association between divergence and environmental difference (partial r)",
       y = "Median phenotypic wright") +
  base_theme
ggsave("vignettes/articles/wright_association.png", fig2, width = 9.5, height = 4.6, dpi = 110)

# Figure 3: gene flow and the match to the environment
gf <- readRDS("data-raw/wright_gene_flow.rds")$results
gf$group <- ifelse(gf$process == "plasticity", "Plasticity (b = 0.15)",
                   paste0("Selection, niche width ", gf$niche))
gf$group <- factor(gf$group, c("Selection, niche width 10", "Selection, niche width 20",
                               "Selection, niche width 40", "Plasticity (b = 0.15)"))
long <- rbind(data.frame(gf[c("group", "emigration")], what = "Environmental association",
                         value = gf$env_assoc),
              data.frame(gf[c("group", "emigration")],
                         what = "Slope of genetic means on the environment",
                         value = ifelse(gf$process == "plasticity", NA, gf$slope)))
med <- stats::aggregate(value ~ group + emigration + what, long, stats::median)
fig3 <- ggplot(med, aes(emigration, value, colour = group)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  facet_wrap(~what) +
  scale_x_log10(breaks = c(0.001, 0.01, 0.1, 0.3), labels = c("0.001", "0.01", "0.1", "0.3")) +
  scale_colour_manual(values = c("#7F2704", "#D55E00", "#FDAE6B", "#0072B2"), name = NULL) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(x = "Emigration per step", y = "Median over replicates") +
  base_theme
ggsave("vignettes/articles/wright_gene_flow.png", fig3, width = 9.5, height = 4.8, dpi = 110)

# Animation: mean phenotype of each site under selection and plasticity, as emigration rises,
# on one patchy landscape with kernel scale 1
set.seed(20261129)
land <- landscape_grid(7, env_bandwidth = 0.3, disp_scale = 1)
emig <- c(0.001, 0.003, 0.01, 0.03, 0.1, 0.3)
one <- function(process, e) {
  set.seed(1)
  if (process == "selection") {
    traits <- data.frame(optimum = 50, sigma = 20, r_max = 3, row.names = "sp1")
    evo <- evolution_control(20, ne_ratio = Inf, env_var = 20)
  } else {
    traits <- data.frame(optimum = 50, sigma = 1e4, r_max = 3, row.names = "sp1")
    evo <- evolution_control(0, ne_ratio = Inf, plasticity = 0.15, env_var = 20)
  }
  sim <- simulate_metacommunity(land, traits, matrix(0.01), n_steps = 300, dispersal = e,
                                extirpation = 0.005, evolution = evo)
  ph <- sim$evolution$phenotype[, 1]
  ph[sim$abundance[, 1] == 0] <- NA
  # standardised within the panel, so that the pattern, not the range, is compared
  data.frame(land$coords, emigration = e, panel = process, value = as.vector(scale(ph)))
}
maps <- do.call(rbind, c(lapply(emig, function(e) rbind(one("selection", e),
                                                         one("plasticity", e))),
                         lapply(emig, function(e)
                           data.frame(land$coords, emigration = e, panel = "environment",
                                      value = as.vector(scale(land$env))))))
maps$panel <- factor(maps$panel, c("environment", "selection", "plasticity"),
                     c("Environment", "Local selection", "Plasticity"))
maps$frame <- factor(format(maps$emigration, scientific = FALSE, drop0trailing = TRUE),
                     format(emig, scientific = FALSE, drop0trailing = TRUE))
anim <- ggplot(maps, aes(x, y, fill = value)) +
  geom_tile(colour = "white") +
  facet_wrap(~panel) +
  coord_equal() +
  scale_fill_distiller(palette = "RdYlBu", limits = c(-2.5, 2.5), oob = scales::squish,
                       name = "Standardised value", na.value = "grey85") +
  labs(title = "Emigration per step: {current_frame}", x = NULL, y = NULL,
       subtitle = "Mean phenotype of each site; grey: empty site") +
  base_theme +
  theme(axis.text = element_blank(), panel.grid = element_blank()) +
  transition_manual(frame)
animate(anim, nframes = length(emig), fps = 1, width = 900, height = 420, res = 96,
        renderer = gifski_renderer("vignettes/articles/wright_maps.gif", loop = TRUE))

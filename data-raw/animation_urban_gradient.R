# Figures for the article "Evolution along a gradient of urbanisation", from
# data-raw/urban_gradient.rds (run data-raw/urban_gradient.R first). Run from the package root;
# needs ggplot2 and patchwork. Writes vignettes/articles/urban_responses.png,
# urban_criteria.png and urban_ponds.png.
source("data-raw/urban_gradient.R")
library(ggplot2)
res <- readRDS("data-raw/urban_gradient.rds")
base_theme <- theme_minimal(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(face = "bold"), legend.position = "bottom")
labels <- c("unchanged/unchanged" = "Control",
            "reduced/unchanged" = "Lower connectivity",
            "unchanged/reduced" = "Lower variance",
            "reduced/reduced" = "Both")
colours <- c("Control" = "grey35", "Lower connectivity" = "#D55E00",
             "Lower variance" = "#0072B2", "Both" = "#009E73")

# Figure 1: responses per pond against urban cover (mean over replicates)
s <- res$sites[res$sites$genetics == "infinitesimal", ]
s$setting <- factor(labels[paste(s$connectivity, s$variance, sep = "/")], labels)
m <- stats::aggregate(cbind(trait_var, load, extirpation) ~ setting + site + urban, s, mean)
long <- rbind(data.frame(m[, 1:3], response = "Trait variation among species", value = m$trait_var),
              data.frame(m[, 1:3], response = "Lag load", value = m$load),
              data.frame(m[, 1:3], response = "Extirpation during urbanisation",
                         value = m$extirpation))
long$response <- factor(long$response, unique(long$response))
fig1 <- ggplot(long, aes(urban, value, colour = setting)) +
  geom_point(size = 1.3, alpha = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.9) +
  facet_wrap(~response, scales = "free_y") +
  scale_colour_manual(values = colours, name = NULL) +
  labs(x = "Urban cover of the pond (%)", y = "Mean over 100 replicates") +
  base_theme
ggsave("vignettes/articles/urban_responses.png", fig1, width = 10, height = 4.4, dpi = 110)

# Figure 2: differences of slopes between treatment and control, with 95% intervals
cr <- res$criteria
cr$label <- c("U1 trait variation\n(lower variance)", "U2 lag load\n(lower connectivity)",
              "U3 extirpation\n(lower connectivity)",
              "U4 genetic variance, loci\n(lower connectivity)")
cr$predicted <- c("lower", "higher", "higher", "lower")
cr$scaled <- cr$difference / abs(cr$difference)
# each difference relative to the slope of its control, so the four share one axis
ctrl <- c(mean(res$slopes$trait_var[res$slopes$cell == cr$control[1]]),
          mean(res$slopes$load[res$slopes$cell == cr$control[2]]),
          mean(res$slopes$extirpation[res$slopes$cell == cr$control[3]]),
          mean(res$slopes$genetic_var[res$slopes$cell == cr$control[4]]))
cr$rel <- 100 * cr$difference / ctrl
cr$rel_lo <- 100 * cr$lower / ctrl
cr$rel_hi <- 100 * cr$upper / ctrl
cr$outcome <- ifelse(cr$pass, "Passed", "Failed")
cr$label <- factor(cr$label, rev(cr$label))
fig2 <- ggplot(cr, aes(rel, label, colour = outcome)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(xmin = rel_lo, xmax = rel_hi), linewidth = 0.9) +
  geom_text(aes(label = paste("predicted:", predicted)), nudge_y = 0.3, size = 3.3,
            colour = "grey30") +
  scale_colour_manual(values = c(Passed = "#009E73", Failed = "#D55E00"), name = NULL) +
  labs(x = "Change in the slope on urban cover (% of the slope of the control)", y = NULL) +
  base_theme
ggsave("vignettes/articles/urban_criteria.png", fig2, width = 8.5, height = 4.4, dpi = 110)

# Figure 3: lag load of each pond during the ramp of urbanisation, with and without the loss
# of connectivity of urban ponds (replicate 1, variance unchanged)
steps <- record[record >= burn - 20]
pond_load <- function(sim, setting) {
  mal <- maladaptation(sim, step = steps)
  mal$site_id <- match(mal$site, rownames(sim$history))
  agg <- stats::aggregate(cbind(w = abundance * load, abundance) ~ step + site_id, mal, sum)
  data.frame(setting = setting, step = agg$step, site = agg$site_id,
             load = agg$w / agg$abundance)
}
sims <- list("Connectivity unchanged" = one_run("unchanged", "unchanged", 1, keep = TRUE),
             "Lower connectivity of urban ponds" = one_run("reduced", "unchanged", 1,
                                                           keep = TRUE))
frames <- do.call(rbind, Map(pond_load, sims, names(sims)))
xy <- as.data.frame(anurans$coords)
names(xy) <- c("lon", "lat")
frames <- cbind(frames, xy[frames$site, ], urban = urban[frames$site],
                city = anurans$city[frames$site])
frames$setting <- factor(frames$setting, names(sims))
# Static panels at four steps replace an animation of 23 frames, in which 16 small maps changed
# too little between frames to be followed: before the ramp, halfway, at its end, and at the end
# of the run.
snap <- c(burn, burn + ramp / 2, burn + ramp, max(frames$step))
snaps <- frames[frames$step %in% snap, ]
snap_lab <- c("Before the ramp", "Halfway through the ramp", "End of the ramp", "End of the run")
snaps$when <- factor(snap_lab[match(snaps$step, snap)], snap_lab)
# one block per city, since the two cities have their own coordinates
city_block <- function(cty, legend) {
  ggplot(snaps[snaps$city == cty, ], aes(lon, lat, size = urban, colour = load)) +
    geom_point(alpha = 0.9) +
    facet_grid(setting ~ when, labeller = label_wrap_gen(width = 20)) +
    scale_colour_viridis_c(option = "inferno", end = 0.95, limits = c(0, 0.6),
                           oob = scales::squish, breaks = seq(0, 0.6, 0.2),
                           name = "Lag load") +
    scale_size_continuous(range = c(0.8, 3.5), limits = c(0, max(urban)),
                          name = "Urban cover (%)") +
    labs(title = cty, x = NULL, y = NULL) +
    base_theme +
    theme(axis.text = element_blank(), panel.grid = element_blank(),
          legend.position = if (legend) "bottom" else "none",
          legend.key.width = grid::unit(1.2, "cm"),
          plot.title = element_text(size = 12))
}
cities <- unique(snaps$city)
fig3 <- patchwork::wrap_plots(city_block(cities[1], FALSE), city_block(cities[2], TRUE),
                              ncol = 1)
ggsave("vignettes/articles/urban_ponds.png", fig3, width = 10, height = 8, dpi = 110)

# Animation for the article "Replicating Livingston et al. (2017)": the spread of Didinium on
# the 10 x 10 grid, weeks 3-6, without disturbance, in one observed landscape (livingston2017)
# and in one simulated landscape with the weekly dispersal of the predator of round 2 (0.1) and
# with the low dispersal of the post hoc analysis (0.02). Run from the package root; needs
# ggplot2, gganimate and gifski, and the functions of data-raw/replication_livingston2017.R.
# Writes vignettes/articles/livingston_spread.gif and livingston_partition.png.
source("data-raw/replication_livingston2017.R")
library(ggplot2)
library(gganimate)

load("data/livingston2017.rda")
obs <- livingston2017[livingston2017$disturbance == "none" & livingston2017$week >= 3, ]
# the observed landscape whose occupancy of Didinium at weeks 4-6 is closest to the mean
occ <- tapply(obs$didinium[obs$week >= 4], obs$replicate[obs$week >= 4], mean)
pick <- as.integer(names(occ)[which.min(abs(occ - mean(occ)))])
obs <- obs[obs$replicate == pick, ]

simulate_one <- function(disp_pred, seed) {
  par <- liv_parameters(1)
  par$disp_pred <- disp_pred
  set.seed(seed)
  s <- liv_simulate(0, par)
  xy <- expand.grid(x = 1:10, y = 1:10)
  s$x <- xy$x[s$patch]
  s$y <- xy$y[s$patch]
  s[s$week >= 3, ]
}
panels <- c("Observed (one landscape)", "Model, predator dispersal 0.1 (round 2)",
            "Model, predator dispersal 0.02 (post hoc)")
keep <- c("x", "y", "week", "seeded", "didinium", "paramecium")
frames <- rbind(cbind(obs[, keep], panel = panels[1]),
                cbind(simulate_one(0.1, 7)[, keep], panel = panels[2]),
                cbind(simulate_one(0.02, 7)[, keep], panel = panels[3]))
frames$panel <- factor(frames$panel, panels)
states <- c("Didinium present", "Didinium absent, Paramecium present",
            "Didinium and Paramecium absent")
frames$state <- factor(ifelse(frames$didinium, states[1],
                              ifelse(frames$paramecium > 0, states[2], states[3])), states)
moran_lab <- do.call(rbind, lapply(split(frames, list(frames$panel, frames$week)), function(d) {
  d <- d[order(d$y, d$x), ]
  data.frame(panel = d$panel[1], week = d$week[1],
             label = sprintf("Moran's I = %.2f",
                             liv_moran(as.numeric(d$didinium), (liv_rook() > 0) * 1)))
}))

p <- ggplot(frames, aes(x, y)) +
  geom_tile(aes(fill = state), colour = "white", linewidth = 0.4) +
  geom_point(data = frames[frames$seeded, ], size = 0.7, colour = "grey20") +
  geom_text(data = moran_lab, aes(x = 5.5, y = 11.2, label = label), size = 3.4) +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_manual(values = stats::setNames(c("#B2182B", "#92C5DE", "grey90"), states),
                    name = NULL, drop = FALSE) +
  coord_equal(ylim = c(0.5, 11.6), clip = "off") +
  labs(title = "Week {current_frame}, without disturbance",
       subtitle = paste("Dots: seeded patches. Didinium was introduced at week 2 in a third of",
                        "the patches.")) +
  theme_minimal(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(face = "bold"), axis.text = element_blank(),
        axis.title = element_blank(), panel.grid = element_blank(), legend.position = "bottom",
        plot.subtitle = element_text(size = 9)) +
  transition_manual(week)
animate(p, nframes = 4, fps = 1, width = 1050, height = 470, res = 96,
        renderer = gifski_renderer("vignettes/articles/livingston_spread.gif", loop = TRUE))

# Static figure: the partition without disturbance (weeks 4-6, mean over landscapes), full and
# partial models, observed and simulated with the predator dispersal of round 2 and of the post
# hoc analysis (50 landscapes). Writes vignettes/articles/livingston_partition.png.
mem <- liv_mem()
sim_summary <- function(disp_pred) {
  par <- liv_parameters(1)
  par$disp_pred <- disp_pred
  sim <- liv_sim_landscapes(50, levels = c(none = 0), par = par,
                            cores = max(1, parallel::detectCores() - 2))
  liv_summary(do.call(rbind, lapply(split(sim, sim$replicate), liv_landscapes, mem = mem)))
}
panels_fig <- c("Observed", "Model, predator dispersal 0.1 (round 2)",
                "Model, predator dispersal 0.02 (post hoc)")
parts <- list(liv_summary(liv_landscapes(livingston2017, mem)), sim_summary(0.1),
              sim_summary(0.02))
bars <- do.call(rbind, lapply(1:3, function(i) {
  s <- parts[[i]]
  s <- s[s$disturbance == "none", ]
  s$didinium[is.na(s$didinium)] <- 0
  do.call(rbind, lapply(seq_len(nrow(s)), function(j) {
    v <- c(Resource = s$resource[j], Didinium = s$didinium[j], Space = s$space[j])
    v <- c(v, "Shared" = max(0, s$explained[j] - sum(v)))
    data.frame(panel = panels_fig[i], model = s$model[j], fraction = names(v), value = unname(v))
  }))
}))
bars$panel <- factor(bars$panel, panels_fig)
bars$model <- factor(bars$model, c("full", "partial"),
                     c("Full model", "Partial model\n(without Didinium)"))
bars$fraction <- factor(bars$fraction, c("Shared", "Space", "Didinium", "Resource"))
fig <- ggplot(bars, aes(model, value, fill = fraction)) +
  geom_col(width = 0.6, colour = "white") +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_manual(values = c(Resource = "#4D9221", Didinium = "#B2182B", Space = "#2166AC",
                               Shared = "grey70"), name = "Fraction") +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  labs(x = NULL, y = "Variation explained") +
  theme_minimal(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.major.x = element_blank(), legend.position = "bottom")
ggsave("vignettes/articles/livingston_partition.png", fig, width = 10.5, height = 4.6, dpi = 110)

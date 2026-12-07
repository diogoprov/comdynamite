# Figures and animation for the article "Defence along a gradient of resource supply", from
# data-raw/spatial_guariento2026.rds (run data-raw/spatial_guariento2026.R first). Run from the
# package root; needs ggplot2. Writes vignettes/articles/defence_qg.png,
# defence_variance.png and defence_clones.png.
library(ggplot2)
res <- readRDS("data-raw/spatial_guariento2026.rds")
all_res <- res$post_hoc$results
base_theme <- theme_minimal(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(face = "bold"), legend.position = "bottom")

# Figure 1: evolved allocation along the gradient (quantitative genetics)
qg <- do.call(rbind, Map(function(r, s) cbind(r$final, setting = s),
                         c(res$qg, res$qg[1], res$post_hoc$qg),
                         c(ifelse(res$grid$same, "d_P = d_N", "d_P = 0"), "d_P = 0",
                           ifelse(res$post_hoc$grid$same, "d_P = d_N", "d_P = 0"))))
qg <- qg[qg$d_n %in% c(0, 1e-2, 0.2, 2), ]
qg$dispersal <- factor(format(qg$d_n, scientific = FALSE, drop0trailing = TRUE),
                       c("0", "0.01", "0.2", "2"))
qg$setting <- factor(qg$setting, c("d_P = d_N", "d_P = 0"),
                     c("Predator disperses as the prey", "Predator does not disperse"))
star <- data.frame(K = res$k, x_star = res$x_star)
fig1 <- ggplot(qg, aes(K, x, colour = dispersal)) +
  geom_line(data = star, aes(K, x_star), colour = "black", linetype = "dashed",
            inherit.aes = FALSE) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  facet_wrap(~setting) +
  scale_x_log10() +
  scale_colour_viridis_d(end = 0.85, name = "Prey dispersal (per unit of time)") +
  labs(x = "Carrying capacity of the resource (K)", y = "Evolved allocation to consumption (x)",
       subtitle = "Dashed line: singular strategy of an isolated site") +
  base_theme
ggsave("vignettes/articles/defence_qg.png", fig1, width = 9.5, height = 4.6, dpi = 110)

# Figure 2: local and regional variance of x among clones against dispersal
cs <- all_res$summary_clones
v <- stats::aggregate(cbind(local_var, regional_var) ~ d_n + setting, cs, mean)
v <- rbind(data.frame(v[, 1:2], scale = "Local (mean over sites)", variance = v$local_var),
           data.frame(v[, 1:2], scale = "Regional (all sites pooled)",
                      variance = v$regional_var))
v$d_plot <- ifelse(v$d_n == 0, 1e-5, v$d_n)
v$setting <- factor(v$setting, c("d_P = d_N", "d_P = 0"),
                    c("Predator disperses as the prey", "Predator does not disperse"))
fig2 <- ggplot(v, aes(d_plot, variance, colour = setting)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  facet_wrap(~scale) +
  scale_x_log10(breaks = c(1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1),
                labels = c("0", "1e-4", "0.001", "0.01", "0.1", "1")) +
  scale_colour_manual(values = c("#D55E00", "#0072B2"), name = NULL) +
  labs(x = "Prey dispersal (per unit of time)",
       y = "Variance of allocation, weighted by biomass") +
  base_theme
ggsave("vignettes/articles/defence_variance.png", fig2, width = 9.5, height = 4.6, dpi = 110)

# Figure 3: biomass of each clone along the gradient over time, without dispersal and with
# prey dispersal 0.2 (the peak of local variance when the predator disperses as well)
pick <- function(runs, grid, d, same) runs[[which(grid$d_n == d & grid$same == same)]]
panels <- list("No dispersal" = res$clones[[1]],
               "Prey and predator disperse (0.2)" = pick(res$clones, res$grid, 0.2, TRUE),
               "Only the prey disperses (0.2)" = pick(res$clones, res$grid, 0.2, FALSE))
clones <- seq(0.04, 1, 0.04)
frames <- do.call(rbind, lapply(names(panels), function(nm) {
  h <- panels[[nm]]$history
  prey <- h[, 2:(length(clones) + 1), , drop = FALSE]
  do.call(rbind, lapply(seq_len(dim(h)[3]), function(t) {
    b <- prey[, , t]
    share <- b / rowSums(b)
    data.frame(panel = nm, time = t * 50, site = rep(seq_along(res$k), length(clones)),
               K = rep(res$k, length(clones)), x = rep(clones, each = length(res$k)),
               share = c(share))
  }))
}))
frames$panel <- factor(frames$panel, names(panels))
frames <- frames[frames$time <= 1500, ]
star$site <- seq_along(res$k)
# Static small multiples instead of an animation: nearly all the change happens before time
# 400, so a GIF spent most of its loop on a still image and was too small to read in the page.
# Rows are the settings, columns four times spaced to catch the fast early phase.
snap_times <- c(50, 150, 400, 1500)
snaps <- frames[frames$time %in% snap_times, ]
snaps$time <- factor(paste("Time", snaps$time), paste("Time", snap_times))
k_lab <- function(k) ifelse(seq_along(k) %% 3 == 1, k, "")
fig3 <- ggplot(snaps, aes(factor(round(K, 1)), x, fill = share)) +
  geom_tile() +
  geom_point(data = star, aes(factor(round(K, 1)), x_star), inherit.aes = FALSE,
             shape = 4, colour = "#D55E00", size = 1.6, stroke = 0.9) +
  facet_grid(panel ~ time, labeller = label_wrap_gen(width = 18)) +
  scale_x_discrete(labels = k_lab) +
  scale_fill_viridis_c(option = "mako", direction = -1, begin = 0.05, limits = c(0, 1),
                       name = "Share of prey biomass") +
  labs(x = "Carrying capacity of the resource (K)", y = "Allocation to consumption (x)",
       subtitle = "Crosses: singular strategy of an isolated site") +
  base_theme +
  theme(panel.grid = element_blank(), strip.text.y = element_text(size = 10))
ggsave("vignettes/articles/defence_clones.png", fig3, width = 9.5, height = 7.2, dpi = 110)

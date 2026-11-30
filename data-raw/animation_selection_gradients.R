# Figure and animation for the article "Measuring selection on simulated individuals", from
# data-raw/selection_gradients.rds (run data-raw/selection_gradients.R first). Run from the
# package root; needs ggplot2, gganimate and gifski. Writes
# vignettes/articles/selection_power.png and selection_recovery.gif.
library(ggplot2)
library(gganimate)
res <- readRDS("data-raw/selection_gradients.rds")
est <- res$estimates[res$estimates$mean_fitness >= 0.5, ]
base_theme <- theme_minimal(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(face = "bold"), legend.position = "bottom")

# Figure: power to detect each gradient against the number of individuals (post hoc)
pw <- res$post_hoc_power
long <- rbind(data.frame(n = pw$n, gradient = "Linear (all populations)", power = pw$power_beta),
              data.frame(n = pw$n, gradient = "Linear (|beta| > 0.1)",
                         power = pw$power_beta_strong),
              data.frame(n = pw$n, gradient = "Quadratic", power = pw$power_gamma))
fig <- ggplot(long, aes(n, power, colour = gradient)) +
  geom_hline(yintercept = c(0.05, 0.8), linetype = c("dotted", "dashed"), colour = "grey40") +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_x_log10(breaks = pw$n) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_colour_manual(values = c("#0072B2", "#009E73", "#D55E00"), name = NULL) +
  labs(x = "Individuals measured per population", y = "Share of populations with a gradient\ndifferent from zero",
       subtitle = "Dotted line: rate of false positives (0.05); dashed line: power of 0.8") +
  base_theme
ggsave("vignettes/articles/selection_power.png", fig, width = 8, height = 4.6, dpi = 110)

# Animation: estimated against true gradients, one frame per number of individuals
set.seed(1)
pick <- do.call(rbind, lapply(split(est, est$n), function(d) d[sample(nrow(d), 600), ]))
frames <- rbind(data.frame(n = pick$n, gradient = "Linear (beta)", true = pick$beta,
                           estimate = pick$beta_hat),
                data.frame(n = pick$n, gradient = "Quadratic (gamma)", true = pick$gamma,
                           estimate = pick$gamma_hat))
frames$frame <- factor(paste(frames$n, "individuals per population"),
                       paste(sort(unique(frames$n)), "individuals per population"))
anim <- ggplot(frames, aes(true, estimate)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey40", linetype = "dashed") +
  geom_point(alpha = 0.35, size = 1.3, colour = "#0072B2") +
  facet_wrap(~gradient, scales = "free") +
  labs(title = "{current_frame}", x = "True gradient (standardised)",
       y = "Estimated gradient", subtitle = "600 populations per frame; dashed line: 1:1") +
  base_theme +
  transition_manual(frame)
animate(anim, nframes = nlevels(frames$frame), fps = 1, width = 900, height = 450, res = 96,
        renderer = gifski_renderer("vignettes/articles/selection_recovery.gif", loop = TRUE))

# Figure: power and error of the slope of beta on the gradient for a fixed budget of 2000
# individuals (data-raw/selection_design.R)
des <- readRDS("data-raw/selection_design.rds")$by_design
des$design <- factor(paste(des$m, "x", des$n), paste(des$m, "x", des$n))
des_long <- rbind(data.frame(design = des$design, measure = "Power to detect the slope",
                             value = des$power),
                  data.frame(design = des$design, measure = "Root mean square error of the slope",
                             value = des$rmse))
fig_design <- ggplot(des_long, aes(design, value, group = 1)) +
  geom_line(linewidth = 0.9, colour = "#0072B2") +
  geom_point(size = 2.2, colour = "#0072B2") +
  facet_wrap(~measure, scales = "free_y") +
  labs(x = "Populations x individuals per population (2000 individuals in all)", y = NULL) +
  base_theme
ggsave("vignettes/articles/selection_design.png", fig_design, width = 9, height = 4, dpi = 110)

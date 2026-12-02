# Figures of the study of Leibold et al. (2019) with simulate_individuals(), from
# data-raw/ibm_leibold_study.rds (written by data-raw/ibm_leibold_study.R). The figures go to
# vignettes/articles/ibm_leibold_classes.png, ibm_leibold_neutrality.png and
# ibm_leibold_persistence.png.

library(ggplot2)
in_file <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(in_file)) in_file <- "data-raw/ibm_leibold_study.rds"
d <- readRDS(in_file)$records
fig_dir <- Sys.getenv("FIG_DIR", "vignettes/articles")
dpi <- as.numeric(Sys.getenv("FIG_DPI", "120"))
labels <- c(none = "No evolution", Nm1 = "Nm = 1", Nm3 = "Nm = 3", main = "Nm = 10\n(main)",
            Nm30 = "Nm = 30", Nm100 = "Nm = 100", e0 = "e = 0", e0.001 = "e = 0.001",
            main_e = "e = 0.01\n(main)", e0.05 = "e = 0.05")
cols <- c("Pre-adapted" = "#0072B2", Switched = "#D55E00", Shared = "grey60")

# patch classes at generation 5000, pooled over the runs that keep both species
mid <- d[d$generation == 5000 & d$both, ]
pool <- do.call(rbind, lapply(split(mid, mid$setting), function(x) {
  data.frame(setting = x$setting[1], class = names(cols),
             share = c(sum(x$preadapted), sum(x$switched), sum(x$shared)) / sum(x$occupied))
}))
ext <- pool[pool$setting == "main", ]
ext$setting <- "main_e"
pool <- rbind(pool, ext)
pool$sweep <- ifelse(pool$setting %in% c("e0", "e0.001", "main_e"), "Patch extinction",
                     "Dispersal")
pool$sweep <- factor(pool$sweep, c("Dispersal", "Patch extinction"))
pool$setting <- factor(pool$setting, names(labels), labels)
pool$class <- factor(pool$class, names(cols))
p1 <- ggplot(pool, aes(setting, share, fill = class)) +
  geom_col(width = 0.7) +
  facet_grid(~sweep, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = cols, name = NULL) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
  labs(x = NULL, y = "Occupied patches at generation 5000") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")
ggsave(file.path(fig_dir, "ibm_leibold_classes.png"), p1, width = 8, height = 4.5, dpi = dpi,
       bg = "white")

# regional neutrality over time, main and no evolution
nt <- d[d$setting %in% c("main", "none") & d$both, ]
nt <- aggregate(cbind(r2_comp, r2_trait) ~ setting + generation, nt, mean)
nt <- rbind(data.frame(nt[1:2], what = "Composition", r2 = nt$r2_comp),
            data.frame(nt[1:2], what = "Community mean breeding value", r2 = nt$r2_trait))
nt$setting <- factor(nt$setting, c("main", "none"), c("With evolution", "No evolution"))
p2 <- ggplot(nt, aes(generation, r2, colour = what)) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~setting) +
  scale_colour_manual(values = c("#0072B2", "#D55E00"), name = NULL) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Generation", y = expression("Adjusted " * R^2 * " of patch type")) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")
ggsave(file.path(fig_dir, "ibm_leibold_neutrality.png"), p2, width = 8, height = 3.8,
       dpi = dpi, bg = "white")

# persistence of both species
ps <- aggregate(both ~ setting + generation, d, mean)
ps <- ps[ps$setting %in% c("none", "Nm1", "Nm3", "main", "Nm30", "Nm100", "e0.05"), ]
ps$setting <- factor(ps$setting, c("none", "Nm1", "Nm3", "main", "Nm30", "Nm100", "e0.05"),
                     c("No evolution", "Nm = 1", "Nm = 3", "Nm = 10 (main)", "Nm = 30",
                       "Nm = 100", "e = 0.05"))
p3 <- ggplot(ps, aes(generation, both, colour = setting)) +
  geom_step(linewidth = 0.7) +
  scale_colour_manual(values = c("grey40", "#E69F00", "#56B4E9", "#000000", "#009E73",
                                 "#0072B2", "#CC79A7"), name = NULL) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
  labs(x = "Generation", y = "Runs that keep both species") +
  theme_minimal(base_size = 11)
ggsave(file.path(fig_dir, "ibm_leibold_persistence.png"), p3, width = 7, height = 4,
       dpi = dpi, bg = "white")

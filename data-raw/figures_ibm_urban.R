# Figures of the study of Urban & De Meester (2009) with the individual-based engine, from
# data-raw/ibm_urban_study.rds (written by data-raw/ibm_urban_study.R).
# Figures go to vignettes/articles/ibm_urban_*.png.

library(ggplot2)
in_file <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(in_file)) in_file <- "data-raw/ibm_urban_study.rds"
res <- readRDS(in_file)
theme_set(theme_minimal(base_size = 11))
save <- function(p, name, w = 8, h = 4) {
  ggsave(file.path(Sys.getenv("FIG_DIR", "vignettes/articles"), name), p, width = w, height = h,
         dpi = as.numeric(Sys.getenv("FIG_DPI", "120")), bg = "white")
}
labels <- c(none = "No evolution", mutation_sp1 = "Mutation, species 1 only",
            mutation_both = "Mutation, both", standing_sp1 = "Standing variation, species 1 only",
            standing_both = "Standing variation, both")
pal <- c("#999999", "#56B4E9", "#0072B2", "#E69F00", "#D55E00")

# 1. share of the new site held by species 1 against the delay (their Fig. 2)
a <- res$fig2
a <- a[a$n1 + a$n2 > 0, ]
a$share <- a$n1 / (a$n1 + a$n2)
sh <- aggregate(share ~ genetic + delay, a, mean)
sh$genetic <- factor(labels[sh$genetic], labels)
p1 <- ggplot(sh, aes(delay, share, colour = genetic)) +
  geom_hline(yintercept = 0.5, colour = "grey80") +
  geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
  scale_colour_manual(values = pal) +
  labs(x = "Delay (time steps; > 0: species 1 arrives first)",
       y = "Share of the new site held by species 1", colour = NULL)
save(p1, "ibm_urban_delay.png", h = 3.6)

# 2. relative dominance of species 1 over the dispersal grid (their Fig. 4)
b <- res$fig4
b$dom <- (b$n1 - b$n2) / 1000
gr <- aggregate(dom ~ m1 + m2, b, mean)
gr$m1 <- factor(gr$m1)
gr$m2 <- factor(gr$m2)
p2 <- ggplot(gr, aes(m1, m2, fill = dom)) + geom_tile() +
  scale_fill_gradient2(low = "#D55E00", mid = "white", high = "#0072B2", limits = c(-1, 1)) +
  labs(x = "Dispersal of species 1", y = "Dispersal of species 2",
       fill = "Dominance of\nspecies 1") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
save(p2, "ibm_urban_dispersal.png", w = 6, h = 4.6)

# 3. share of its own source held by the winner of the new site over time (their Fig. 3)
c3 <- res$fig3
last <- c3[c3$step == max(c3$step), c("m", "rep", "new1", "new2")]
last$win1 <- last$new1 >= last$new2
c3 <- merge(c3, last[, c("m", "rep", "win1")])
c3$own <- ifelse(c3$win1, c3$src1_sp1 / (c3$src1_sp1 + c3$src1_sp2),
                 c3$src2_sp2 / (c3$src2_sp1 + c3$src2_sp2))
ow <- aggregate(own ~ m + step, c3, mean)
ow$m <- factor(paste("m =", ow$m))
p3 <- ggplot(ow, aes(step, own, colour = m)) +
  geom_hline(yintercept = 0.5, colour = "grey80") + geom_line(linewidth = 0.8) +
  scale_colour_manual(values = c("#56B4E9", "#009E73", "#D55E00")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Time step", y = "Share of its own source held\nby the winner of the new site",
       colour = NULL)
save(p3, "ibm_urban_source.png", h = 3.2)

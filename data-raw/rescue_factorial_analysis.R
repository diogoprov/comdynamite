# Analysis of phase 2 of question 27 (dev/plano-pergunta-27.md), from the output of
# data-raw/rescue_factorial.R. The criteria below were fixed on 2026-12-25, before the factorial
# was run.
#
# Response: the contribution phi of each mechanism in each replicate. The partition is linear in
# the values v(S), so the phi of a cell is the mean of the phi of its replicates, and each
# replicate is one observation. Replicates with nothing to rescue (an NA outcome) are left out.
#
# Model, for each outcome (population, species, community) and mechanism (A, D, F, T), fitted
# with lme4:
#   phi ~ topology + log10(dispersal) + genetic_var + change + log(n_species) + inter
#         + (1 | landscape),
# with `landscape` the replicate within its topology (the same landscape in every cell, because
# every cell uses the same seed). Intervals are Wald 95% intervals. Means by level of a factor
# have 95% intervals from 2000 bootstrap resamples of the landscapes.
#
# Hypotheses (section 6 of the plan) and when each counts as supported:
#   H1  At the population level, the slope of log10(dispersal) is negative for phi_A and positive
#       for phi_D, both intervals excluding 0.
#   H2  At the population level, phi_F changes sign along dispersal: its mean is above 0 at
#       dispersal 0.001 and below 0 at dispersal 0.3, both intervals excluding 0. The design
#       does not set how well adapted the sources are, so dispersal stands in for the contrast
#       between few immigrants from adapted sources and many from poorly adapted ones.
#   H3  At the community level, the slopes of log10(dispersal) and log(n_species) are positive
#       for phi_T, both intervals excluding 0; and at the population level the mean of phi_T is
#       below 0, its interval excluding 0. The share of cells with a negative phi_A at the
#       community level (monopolisation) is reported, without a criterion.
#   Open  The river against the grid, for phi_A and phi_D at the population level: reported, with
#       no hypothesis.
# H4 (loss of habitat) is not in this factorial.
#
# Sensitivity: H3 at the community level again with the number of species present at the onset
# (log, `species_t0`) in place of the pool.
#
# Run from the root of the package, after data-raw/rescue_factorial.R. INPUT and OUTPUT change
# the files.
suppressMessages(devtools::load_all(".", quiet = TRUE))
input <- Sys.getenv("INPUT", "data-raw/rescue_factorial.rds")
output <- Sys.getenv("OUTPUT", "data-raw/rescue_factorial_analysis.rds")
res <- readRDS(input)
v <- res$values
OUTCOME <- c("population", "species", "community")
MECH <- c("A", "D", "F", "T")

# --- phi of each replicate --------------------------------------------------------------------

v$key <- paste(v$cell, v$replicate, sep = ":")
start <- v[v$outcome %in% c("species_t0", "local_t0"), ]
start <- stats::aggregate(value ~ key + outcome, start, mean)
start <- stats::reshape(start, idvar = "key", timevar = "outcome", direction = "wide")
names(start) <- sub("^value\\.", "", names(start))

phi <- do.call(rbind, lapply(OUTCOME, function(o) {
  x <- v[v$outcome == o, ]
  parts <- split(x, x$key)
  do.call(rbind, lapply(parts, function(p) {
    val <- stats::setNames(p$value, p$combination)
    if (anyNA(val)) return(NULL)
    sh <- rescue_shapley(val)
    it <- rescue_interactions(val)
    d <- p[1, c("cell", "topology", "dispersal", "genetic_var", "change", "n_species", "inter",
                "replicate", "key")]
    cbind(d, outcome = o, total = val[["ADFT"]] - val[["none"]],
          as.list(stats::setNames(sh, paste0("phi_", names(sh)))),
          as.list(stats::setNames(it, paste0("int_", names(it)))), row.names = NULL)
  }))
}))
phi <- merge(phi, start, by = "key")
phi$landscape <- paste(phi$topology, phi$replicate, sep = ":")
for (f in c("topology", "change")) phi[[f]] <- factor(phi[[f]])
phi$topology <- stats::relevel(phi$topology, "grid")
phi$change <- stats::relevel(phi$change, "gradual")
phi$genetic_var <- factor(phi$genetic_var)
phi$inter <- factor(phi$inter)

# --- models -----------------------------------------------------------------------------------

fit <- function(o, j, pool = "log(n_species)") {
  f <- stats::as.formula(paste0("phi_", j, " ~ topology + log10(dispersal) + genetic_var + ",
                                "change + ", pool, " + inter + (1 | landscape)"))
  m <- lme4::lmer(f, data = phi[phi$outcome == o, ])
  ci <- suppressMessages(stats::confint(m, method = "Wald", parm = "beta_"))
  data.frame(outcome = o, mechanism = j, term = rownames(ci),
             estimate = lme4::fixef(m)[rownames(ci)],
             lower = ci[, 1], upper = ci[, 2], row.names = NULL)
}
coefs <- do.call(rbind, lapply(OUTCOME, function(o) do.call(rbind, lapply(MECH, fit, o = o))))
coef_of <- function(o, j, term, tab = coefs) {
  tab[tab$outcome == o & tab$mechanism == j & tab$term == term, ]
}

# means by level with intervals from resampling landscapes
boot_mean <- function(x, landscape, n = 2000) {
  by_l <- tapply(x, landscape, mean)
  w <- tapply(x, landscape, length)
  b <- replicate(n, {
    s <- sample(names(by_l), replace = TRUE)
    sum(by_l[s] * w[s]) / sum(w[s])
  })
  c(mean = mean(x), lower = stats::quantile(b, 0.025, names = FALSE),
    upper = stats::quantile(b, 0.975, names = FALSE))
}
set.seed(2028)
by_dispersal <- do.call(rbind, lapply(OUTCOME, function(o) {
  do.call(rbind, lapply(MECH, function(j) {
    do.call(rbind, lapply(sort(unique(phi$dispersal)), function(d) {
      s <- phi[phi$outcome == o & phi$dispersal == d, ]
      data.frame(outcome = o, mechanism = j, dispersal = d,
                 t(boot_mean(s[[paste0("phi_", j)]], s$landscape)))
    }))
  }))
}))

# --- hypotheses -------------------------------------------------------------------------------

excludes_zero <- function(r, sign) if (sign > 0) r$lower > 0 else r$upper < 0
h1 <- list(A = coef_of("population", "A", "log10(dispersal)"),
           D = coef_of("population", "D", "log10(dispersal)"))
h1$supported <- excludes_zero(h1$A, -1) && excludes_zero(h1$D, 1)

f_low <- by_dispersal[by_dispersal$outcome == "population" & by_dispersal$mechanism == "F" &
                        by_dispersal$dispersal == min(phi$dispersal), ]
f_high <- by_dispersal[by_dispersal$outcome == "population" & by_dispersal$mechanism == "F" &
                         by_dispersal$dispersal == max(phi$dispersal), ]
h2 <- list(low = f_low, high = f_high,
           supported = f_low$lower > 0 && f_high$upper < 0)

pop_t <- phi[phi$outcome == "population", ]
h3 <- list(dispersal = coef_of("community", "T", "log10(dispersal)"),
           pool = coef_of("community", "T", "log(n_species)"),
           population_T = boot_mean(pop_t$phi_T, pop_t$landscape))
h3$supported <- excludes_zero(h3$dispersal, 1) && excludes_zero(h3$pool, 1) &&
  h3$population_T[["upper"]] < 0
cell_a <- stats::aggregate(phi_A ~ cell, phi[phi$outcome == "community", ], mean)
h3$share_cells_negative_A <- mean(cell_a$phi_A < 0)
sens <- fit("community", "T", pool = "log(species_t0)")
h3$sensitivity_species_t0 <- sens[sens$term == "log(species_t0)", ]

open_river <- coefs[coefs$outcome == "population" & coefs$mechanism %in% c("A", "D") &
                      coefs$term == "topologyriver", ]

# --- description ------------------------------------------------------------------------------

phi_cols <- paste0("phi_", MECH)
cell_means <- stats::aggregate(phi[, c("total", phi_cols, "int_AxF", "int_AxT")],
                               phi[, c("outcome", "cell", "topology", "dispersal", "genetic_var",
                                       "change", "n_species", "inter")], mean)
abs_sum <- rowSums(abs(cell_means[, phi_cols]))
for (j in MECH) {
  cell_means[[paste0("share_", j)]] <- ifelse(abs_sum > 0, cell_means[[paste0("phi_", j)]] /
                                                abs_sum, NA)
}

cat("\nH1 (population; slope of log10 dispersal):\n")
print(rbind(h1$A, h1$D), digits = 3)
cat("supported:", h1$supported, "\n")
cat("\nH2 (population; mean phi_F at the lowest and highest dispersal):\n")
print(rbind(h2$low, h2$high), digits = 3)
cat("supported:", h2$supported, "\n")
cat("\nH3 (community phi_T slopes; population mean phi_T):\n")
print(rbind(h3$dispersal, h3$pool), digits = 3)
print(h3$population_T, digits = 3)
cat("supported:", h3$supported, "\n")
cat("share of cells with negative community phi_A:", format(h3$share_cells_negative_A,
                                                             digits = 3), "\n")
cat("sensitivity, species at the onset in place of the pool:\n")
print(h3$sensitivity_species_t0, digits = 3)
cat("\nOpen question, river - grid (population):\n")
print(open_river, digits = 3)

saveRDS(list(phi = phi, coefs = coefs, by_dispersal = by_dispersal, cell_means = cell_means,
             h1 = h1, h2 = h2, h3 = h3, open_river = open_river,
             cells_done = res$cells_done, settings = res$settings,
             session = utils::sessionInfo()),
        output)
cat("\nSaved to", output, "\n")

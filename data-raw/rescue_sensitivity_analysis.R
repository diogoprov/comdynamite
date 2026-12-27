# Analysis of the sensitivity run of question 27 (data-raw/rescue_sensitivity.R) against phase 2
# (data-raw/rescue_factorial.rds) on the same 90 cells. The criteria were fixed in the plan
# (dev/plano-pergunta-27.md, "Sensibilidade às definições") before the run.
#
# For each definition (phase 2 = "default", "no_variance", "stay"), phi of each replicate, then:
#
# 1. H1-H3 with the rules of data-raw/rescue_factorial_analysis.R, on these cells, with the
#    model phi ~ topology + log10(dispersal) + genetic_var + log(n_species) + (1 | landscape)
#    (change and inter are fixed in these cells). A definition is robust for a hypothesis if
#    its verdict is the one of "default" on the same cells.
# 2. Agreement of the cell means of phi with "default": Spearman rho over the 90 cells and the
#    mean difference, with 95% intervals from 2000 resamples of the landscapes, for each
#    mechanism at the population and community levels. The ranking of the cells is stable if
#    rho >= 0.8.
#
# INPUT, PHASE2 and OUTPUT change the files.
suppressMessages(devtools::load_all(".", quiet = TRUE))
input <- Sys.getenv("INPUT", "data-raw/rescue_sensitivity.rds")
phase2 <- Sys.getenv("PHASE2", "data-raw/rescue_factorial.rds")
output <- Sys.getenv("OUTPUT", "data-raw/rescue_sensitivity_analysis.rds")
N_BOOT <- 2000
set.seed(2030)
sens <- readRDS(input)
f2 <- readRDS(phase2)
cells <- sens$cells
OUTCOME <- c("population", "community")
MECH <- c("A", "D", "F", "T")

v2 <- f2$values[f2$values$cell %in% cells, ]
v2 <- cbind(variant = "default", v2)
v <- rbind(v2[names(sens$values)], sens$values)
# only cells that every definition has
full <- Reduce(intersect, lapply(split(v$cell, v$variant), unique))
v <- v[v$cell %in% full & v$outcome %in% OUTCOME, ]

v$key <- paste(v$variant, v$cell, v$replicate, v$outcome, sep = ":")
phi <- do.call(rbind, lapply(split(v, v$key), function(p) {
  val <- stats::setNames(p$value, p$combination)
  if (anyNA(val)) return(NULL)
  sh <- rescue_shapley(val)
  d <- p[1, c("variant", "cell", "topology", "dispersal", "genetic_var", "n_species",
              "replicate", "outcome")]
  cbind(d, as.list(stats::setNames(sh, paste0("phi_", names(sh)))), row.names = NULL)
}))
phi$landscape <- paste(phi$topology, phi$replicate, sep = ":")
phi$topology <- stats::relevel(factor(phi$topology), "grid")
phi$genetic_var <- factor(phi$genetic_var)
variants <- c("default", setdiff(unique(phi$variant), "default"))

fit <- function(x, j) {
  m <- lme4::lmer(stats::as.formula(paste0("phi_", j, " ~ topology + log10(dispersal) + ",
                                           "genetic_var + log(n_species) + (1 | landscape)")),
                  data = x)
  ci <- suppressMessages(stats::confint(m, method = "Wald", parm = "beta_"))
  data.frame(term = rownames(ci), estimate = lme4::fixef(m)[rownames(ci)], lower = ci[, 1],
             upper = ci[, 2], row.names = NULL)
}
boot_mean <- function(x, landscape) {
  by_l <- tapply(x, landscape, mean)
  w <- tapply(x, landscape, length)
  b <- replicate(N_BOOT, {
    s <- sample(names(by_l), replace = TRUE)
    sum(by_l[s] * w[s]) / sum(w[s])
  })
  c(mean = mean(x), lower = stats::quantile(b, 0.025, names = FALSE),
    upper = stats::quantile(b, 0.975, names = FALSE))
}
term_row <- function(tab, term) tab[tab$term == term, c("estimate", "lower", "upper")]

# 1. the hypotheses under each definition
hyp <- do.call(rbind, lapply(variants, function(vr) {
  pop <- phi[phi$variant == vr & phi$outcome == "population", ]
  com <- phi[phi$variant == vr & phi$outcome == "community", ]
  a <- term_row(fit(pop, "A"), "log10(dispersal)")
  d <- term_row(fit(pop, "D"), "log10(dispersal)")
  ct <- fit(com, "T")
  t_disp <- term_row(ct, "log10(dispersal)")
  t_pool <- term_row(ct, "log(n_species)")
  lo <- pop[pop$dispersal == min(pop$dispersal), ]
  hi <- pop[pop$dispersal == max(pop$dispersal), ]
  f_lo <- boot_mean(lo$phi_F, lo$landscape)
  f_hi <- boot_mean(hi$phi_F, hi$landscape)
  pt <- boot_mean(pop$phi_T, pop$landscape)
  rbind(
    data.frame(variant = vr, hypothesis = "H1", statistic = c("A ~ log10 dispersal",
                                                              "D ~ log10 dispersal"),
               rbind(a, d), supported = a$upper < 0 && d$lower > 0),
    data.frame(variant = vr, hypothesis = "H2",
               statistic = c("mean F, dispersal 0.001", "mean F, dispersal 0.3"),
               estimate = c(f_lo[["mean"]], f_hi[["mean"]]),
               lower = c(f_lo[["lower"]], f_hi[["lower"]]),
               upper = c(f_lo[["upper"]], f_hi[["upper"]]),
               supported = f_lo[["lower"]] > 0 && f_hi[["upper"]] < 0),
    data.frame(variant = vr, hypothesis = "H3",
               statistic = c("community T ~ log10 dispersal", "community T ~ log pool",
                             "mean population T"),
               rbind(t_disp, t_pool, data.frame(estimate = pt[["mean"]], lower = pt[["lower"]],
                                                upper = pt[["upper"]])),
               supported = t_disp$lower > 0 && t_pool$lower > 0 && pt[["upper"]] < 0))
}))
verdicts <- unique(hyp[c("variant", "hypothesis", "supported")])
verdicts$same_as_default <- verdicts$supported ==
  verdicts$supported[match(paste("default", verdicts$hypothesis),
                           paste(verdicts$variant, verdicts$hypothesis))]
rownames(hyp) <- NULL

# 2. agreement of the cell means with the definitions of phase 2
cell_means <- stats::aggregate(phi[paste0("phi_", MECH)],
                               phi[c("variant", "outcome", "cell", "topology")], mean)
by_land <- stats::aggregate(phi[paste0("phi_", MECH)],
                            phi[c("variant", "outcome", "cell", "landscape")], mean)
agreement <- do.call(rbind, lapply(setdiff(variants, "default"), function(vr) {
  do.call(rbind, lapply(OUTCOME, function(o) do.call(rbind, lapply(MECH, function(j) {
    col <- paste0("phi_", j)
    base <- by_land[by_land$variant == "default" & by_land$outcome == o, ]
    alt <- by_land[by_land$variant == vr & by_land$outcome == o, ]
    both <- merge(base[c("cell", "landscape", col)], alt[c("cell", "landscape", col)],
                  by = c("cell", "landscape"), suffixes = c("_default", "_alt"))
    stat <- function(rows) {
      x <- both[rows, ]
      mb <- tapply(x[[paste0(col, "_default")]], x$cell, mean)
      ma <- tapply(x[[paste0(col, "_alt")]], x$cell, mean)
      c(rho = suppressWarnings(stats::cor(mb, ma, method = "spearman")),
        difference = mean(ma - mb))
    }
    est <- stat(seq_len(nrow(both)))
    rows_of <- split(seq_len(nrow(both)), both$landscape)
    b <- replicate(N_BOOT, stat(unlist(rows_of[sample(names(rows_of), replace = TRUE)],
                                       use.names = FALSE)))
    q <- function(x) stats::quantile(x, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
    data.frame(variant = vr, outcome = o, mechanism = j, n_cells = length(unique(both$cell)),
               rho = est[["rho"]], rho_lower = q(b["rho", ])[1], rho_upper = q(b["rho", ])[2],
               difference = est[["difference"]], diff_lower = q(b["difference", ])[1],
               diff_upper = q(b["difference", ])[2], stable = est[["rho"]] >= 0.8)
  }))))
}))
means <- stats::aggregate(phi[paste0("phi_", MECH)], phi[c("variant", "outcome")], mean)

cat("Cells:", length(full), "\n")
cat("\nMean phi by definition:\n")
print(means, digits = 3, row.names = FALSE)
cat("\n1. Hypotheses (rules of phase 2, on these cells):\n")
print(hyp, digits = 3, row.names = FALSE)
cat("\nVerdicts:\n")
print(verdicts, row.names = FALSE)
cat("\n2. Agreement of the cell means with phase 2 (stable: rho >= 0.8):\n")
print(agreement, digits = 3, row.names = FALSE)

saveRDS(list(cells = full, means = means, hypotheses = hyp, verdicts = verdicts,
             agreement = agreement, cell_means = cell_means,
             settings = list(n_boot = N_BOOT), session = utils::sessionInfo()),
        output)
cat("\nSaved to", output, "\n")

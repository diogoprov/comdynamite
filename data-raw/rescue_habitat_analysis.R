# Analysis of the H4 block of question 27 (data-raw/rescue_habitat.R). The criteria were fixed in
# the plan (dev/plano-pergunta-27.md, "Bloco da H4: perda de habitat") before the run.
#
# phi of each replicate (population and community), then, at the population level, with
#   phi ~ topology + log10(dispersal) + genetic_var + loss + (1 | landscape)
# and 95% Wald intervals:
#
# H4a  the slope of loss is negative for phi_D + phi_F, and negative for
#      (phi_D + phi_F) - phi_A: habitat loss lowers the contribution of immigration and gene flow,
#      and lowers it more than that of adaptation. Both intervals must exclude 0.
# H4b  the rescue that is left is adaptation in place: the share of adaptation,
#      phi_A / (phi_A + phi_D + phi_F) from the means over the cells, is higher with loss 0.6
#      than with loss 0; the interval of the difference, from 2000 resamples of the landscapes
#      (the same landscapes at every loss), must exclude 0.
# H4 is supported if H4a and H4b are.
#
# Described, without a criterion: the same models at the community level; phi by loss and
# dispersal; the slope of loss for phi_A and phi_D + phi_F with its interaction with
# log10(dispersal); the total rescue v(ADFT) - v(none) by loss; the connectivity of the habitat
# that remains (share of the emigrants of a remaining site that land in habitat); and a check
# that the cells with loss 0 are those of phase 2.
#
# INPUT, PHASE2 and OUTPUT change the files.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
source("data-raw/rescue_habitat_scenario.R")
input <- Sys.getenv("INPUT", "data-raw/rescue_habitat.rds")
phase2 <- Sys.getenv("PHASE2", "data-raw/rescue_factorial.rds")
output <- Sys.getenv("OUTPUT", "data-raw/rescue_habitat_analysis.rds")
N_BOOT <- 2000
set.seed(2031)
run <- readRDS(input)
OUTCOME <- c("population", "community")
MECH <- c("A", "D", "F", "T")
v <- run$values

# check: loss 0 against phase 2
f2 <- readRDS(phase2)$values
keys <- c("topology", "dispersal", "genetic_var", "change", "n_species", "inter", "replicate",
          "outcome", "combination")
zero <- merge(v[v$loss == 0, c(keys, "value")], f2[c(keys, "value")], by = keys)
same_as_phase2 <- c(rows = nrow(zero), identical = sum(zero$value.x == zero$value.y))
rm(f2)

v <- v[v$outcome %in% c(OUTCOME), ]
v$key <- paste(v$cell, v$replicate, v$outcome, sep = ":")
phi <- do.call(rbind, lapply(split(v, v$key), function(p) {
  val <- stats::setNames(p$value, p$combination)
  if (anyNA(val)) return(NULL)
  sh <- rescue_shapley(val)
  d <- p[1, c("cell", "topology", "dispersal", "genetic_var", "loss", "replicate", "outcome")]
  cbind(d, as.list(stats::setNames(sh, paste0("phi_", names(sh)))),
        total = val[["ADFT"]] - val[["none"]], all = val[["ADFT"]], row.names = NULL)
}))
phi$phi_DF <- phi$phi_D + phi$phi_F
phi$phi_C <- phi$phi_DF - phi$phi_A
phi$landscape <- paste(phi$topology, phi$replicate, sep = ":")
phi$topology <- stats::relevel(factor(phi$topology), "grid")
phi$genetic_var <- factor(phi$genetic_var)

fit <- function(x, j, interaction = FALSE) {
  rhs <- "topology + log10(dispersal) + genetic_var + loss"
  if (interaction) rhs <- paste(rhs, "+ loss:log10(dispersal)")
  form <- stats::as.formula(paste0(j, " ~ ", rhs, " + (1 | landscape)"))
  m <- suppressMessages(lme4::lmer(form, data = x))
  ci <- suppressMessages(stats::confint(m, method = "Wald", parm = "beta_"))
  data.frame(response = j, term = rownames(ci), estimate = lme4::fixef(m)[rownames(ci)],
             lower = ci[, 1], upper = ci[, 2], row.names = NULL)
}
RESP <- c(paste0("phi_", c(MECH, "DF", "C")), "total")
coefs <- do.call(rbind, lapply(OUTCOME, function(o) {
  x <- phi[phi$outcome == o, ]
  cbind(outcome = o, do.call(rbind, lapply(RESP, function(j) fit(x, j))))
}))
loss_slopes <- coefs[coefs$term == "loss", ]
interactions <- do.call(rbind, lapply(OUTCOME, function(o) {
  x <- phi[phi$outcome == o, ]
  tab <- do.call(rbind, lapply(c("phi_A", "phi_DF"), function(j) fit(x, j, TRUE)))
  cbind(outcome = o, tab[tab$term %in% c("loss", "log10(dispersal):loss"), ])
}))

# H4a
pop_slopes <- loss_slopes[loss_slopes$outcome == "population", ]
s_df <- pop_slopes[pop_slopes$response == "phi_DF", ]
s_c <- pop_slopes[pop_slopes$response == "phi_C", ]
h4a <- s_df$upper < 0 && s_c$upper < 0

# H4b: share of adaptation at loss 0.6 against 0, resampling landscapes
share_a <- function(x) {
  m <- colMeans(x[c("phi_A", "phi_D", "phi_F")])
  m[["phi_A"]] / sum(m)
}
pop <- phi[phi$outcome == "population", ]
lo <- pop[pop$loss == 0, ]
hi <- pop[pop$loss == 0.6, ]
diff_share <- function(lands) {
  pick <- function(x) x[unlist(split(seq_len(nrow(x)), x$landscape)[lands], use.names = FALSE), ]
  share_a(pick(hi)) - share_a(pick(lo))
}
lands <- unique(pop$landscape)
b <- replicate(N_BOOT, diff_share(sample(lands, replace = TRUE)))
h4b_tab <- data.frame(share_loss_0 = share_a(lo), share_loss_0.6 = share_a(hi),
                      difference = share_a(hi) - share_a(lo),
                      lower = stats::quantile(b, 0.025, names = FALSE),
                      upper = stats::quantile(b, 0.975, names = FALSE))
h4b <- h4b_tab$lower > 0
verdict <- data.frame(part = c("H4a", "H4b", "H4"), supported = c(h4a, h4b, h4a && h4b))

# descriptions
by_loss <- stats::aggregate(phi[c(paste0("phi_", c(MECH, "DF")), "total", "all")],
                            phi[c("outcome", "loss")], mean)
by_loss_dispersal <- stats::aggregate(phi[paste0("phi_", c("A", "D", "F", "T"))],
                                      phi[c("outcome", "loss", "dispersal")], mean)
reps <- sort(unique(phi$replicate))
connectivity <- do.call(rbind, lapply(levels(phi$topology), function(tp) {
  do.call(rbind, lapply(sort(unique(phi$loss)), function(l) {
    cv <- vapply(reps, function(r) {
      cell_seed(run$settings$seed + r - 1)
      hl <- habitat_landscape(tp, l)
      remaining_connectivity(hl$landscape, hl$lost)
    }, numeric(1))
    data.frame(topology = tp, loss = l, connectivity = mean(cv), sd = stats::sd(cv))
  }))
}))

cat("Cells:", length(unique(phi$cell)), "| replicates per cell:", length(reps), "\n")
cat("Loss 0 against phase 2:", same_as_phase2[["identical"]], "of", same_as_phase2[["rows"]],
    "values identical\n")
cat("\nConnectivity of the remaining habitat:\n")
print(connectivity, digits = 3, row.names = FALSE)
cat("\nMean phi by loss:\n")
print(by_loss, digits = 3, row.names = FALSE)
cat("\nSlope of loss (model with topology, dispersal and G):\n")
print(loss_slopes, digits = 3, row.names = FALSE)
cat("\nH4b, share of adaptation phi_A / (phi_A + phi_D + phi_F), population:\n")
print(h4b_tab, digits = 3, row.names = FALSE)
cat("\nVerdict:\n")
print(verdict, row.names = FALSE)
cat("\nLoss x log10(dispersal), described:\n")
print(interactions, digits = 3, row.names = FALSE)
cat("\nMean phi by loss and dispersal:\n")
print(by_loss_dispersal, digits = 3, row.names = FALSE)

saveRDS(list(phi = phi, coefficients = coefs, loss_slopes = loss_slopes,
             interactions = interactions, h4b = h4b_tab, verdict = verdict,
             by_loss = by_loss, by_loss_dispersal = by_loss_dispersal,
             connectivity = connectivity, same_as_phase2 = same_as_phase2,
             settings = list(n_boot = N_BOOT), session = utils::sessionInfo()),
        output)
cat("\nSaved to", output, "\n")

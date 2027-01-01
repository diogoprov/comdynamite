# Analysis of genetic_dilution_extensions.R. Criteria: dev/criterios-diluicao-extensoes.md.
#
#   Rscript data-raw/genetic_dilution_extensions_analysis.R       PILOT=1 for the pilot
#
# Writes data-raw/genetic_dilution_extensions.rds (not in the pilot).

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("extensions", if (pilot) "_pilot" else ""))
part <- function(x) readRDS(file.path(jobs_dir, paste0("dilution_ext_", x, ".rds")))
r2 <- function(y, p) 1 - sum((y - p)^2) / sum((y - mean(y))^2)
ci <- function(x) {
  half <- 1.96 * stats::sd(x) / sqrt(length(x))
  c(value = mean(x), low = mean(x) - half, high = mean(x) + half)
}
# difference of two independent sets of replicates
ci_diff <- function(a, b) {
  half <- 1.96 * sqrt(stats::var(a) / length(a) + stats::var(b) / length(b))
  c(value = mean(a) - mean(b), low = mean(a) - mean(b) - half, high = mean(a) - mean(b) + half)
}

# E1. The threshold of dominance with trait-dependent competition ----
trait <- part("trait")
crossing <- function(dist, share) stats::approx(share, dist, 0.75, ties = mean)$y
boot <- function(z) {
  by_dist <- split(z$share, z$dist)
  at <- as.numeric(names(by_dist))
  crossing(at, vapply(by_dist, function(v) mean(sample(v, replace = TRUE)), 0))
}
set.seed(1)
threshold <- do.call(rbind, lapply(split(trait$threshold, trait$threshold$w), function(z) {
  mean_share <- tapply(z$share, z$dist, mean)
  draws <- replicate(1000, boot(z))
  data.frame(w = z$w[1], predicted = trait$critical$dist[trait$critical$w == z$w[1]],
             crossing = crossing(as.numeric(names(mean_share)), mean_share),
             low = stats::quantile(draws, 0.025), high = stats::quantile(draws, 0.975))
}))
cells <- merge(stats::aggregate(cbind(share, lag) ~ w + dist, trait$threshold, mean),
               stats::setNames(trait$predicted[c("w", "dist", "share", "lag")],
                               c("w", "dist", "theory_share", "theory_lag")))
# far enough above the threshold for ecological drift not to blur it
above <- cells$dist >= trait$critical$dist[match(cells$w, trait$critical$w)] + 2
e1 <- c(share = max(abs(cells$share - cells$theory_share)[above]),
        lag = max(abs(cells$lag - cells$theory_lag)[above]))

# E2 and E3. Total of immigrants fixed, and immigrants per species fixed ----
individuals <- part("individuals")
contrast <- function(x, set, w, to) {
  ci_diff(x$lag[x$set == set & x$w == w & x$species == to],
          x$lag[x$set == set & x$w == w & x$species == 1])
}
plan <- rbind(expand.grid(engine = c("population", "individuals"), set = "total",
                          w = c(Inf, 20, 10), to = 16),
              expand.grid(engine = c("population", "individuals"), set = "each",
                          w = c(Inf, 20, 10), to = c(8, 16)))
supply <- cbind(plan, t(mapply(function(engine, set, w, to) {
  contrast(if (engine == "population") trait$supply else individuals, set, w, to)
}, as.character(plan$engine), as.character(plan$set), plan$w, plan$to)))
rownames(supply) <- NULL
supply_cells <- stats::aggregate(cbind(lag, theory_lag) ~ set + species + w, trait$supply, mean)
e2_fit <- vapply(split(supply_cells, supply_cells$set), function(z) r2(z$lag, z$theory_lag), 0)
individual_cells <- stats::aggregate(cbind(share, lag, g) ~ set + species + w, individuals, mean)

# E4. Species that stay adapted ----
coexistence <- part("coexistence")
stable <- stats::aggregate(cbind(stable, adapted, n_stable) ~ species + inter + total, coexistence,
                           mean)
by_state <- coexistence[coexistence$stable & coexistence$adapted > 0, ]
by_state <- merge(stats::aggregate(cbind(lag, theory_lag, one_dominant_lag) ~ species + inter +
                                     total + adapted, by_state, mean),
                  stats::aggregate(cbind(n = rep) ~ species + inter + total + adapted, by_state,
                                   length))
common <- by_state$n >= if (pilot) 2 else 10
e4 <- c(states = r2(by_state$lag[common], by_state$theory_lag[common]),
        one_dominant = r2(by_state$lag[common], by_state$one_dominant_lag[common]))

# E5. Drift around the threshold ----
drift <- stats::aggregate(cbind(share, lag, theory_share, theory_lag) ~ dist, part("drift"), mean)

# E6. Mutation and drift ----
mutation <- part("mutation")
per_run <- stats::aggregate(cbind(mean_lag, lag) ~ rep + dynamic + species + dist, mutation, mean)
change <- function(dynamic, dist, v) {
  z <- per_run[per_run$dynamic == dynamic & per_run$dist == dist, ]
  z[[v]][z$species == 16] - z[[v]][z$species == 1]
}
e6 <- rbind("D = 3, mean lag, 1 to 16 species, G constant" = ci(change(FALSE, 3, "mean_lag")),
            "D = 3, mean lag, 1 to 16 species, G dynamic" = ci(change(TRUE, 3, "mean_lag")),
            "D = 3, dynamic minus constant" =
              ci_diff(change(TRUE, 3, "mean_lag"), change(FALSE, 3, "mean_lag")),
            "D = 15, dominant, 1 to 16 species, G dynamic" = ci(change(TRUE, 15, "lag")))

# S1 to S3. The change of sign, with the same start ----
# Criteria: dev/criterios-diluicao-inversao.md
sign <- list(population = part("sign_population"), individuals = part("sign_individuals"))
sign$individuals$g <- 6          # variance of the sources; the one reached is not fixed
lags <- function(engine, start, k, w, g = 6) {
  z <- sign[[engine]]
  z$lag[z$start == start & z$species == k & z$w == w & z$g == g]
}
sign_plan <- rbind(expand.grid(engine = names(sign), start = c("adapted", "source"), to = c(8, 16),
                               w = c(Inf, 10), g = 6, stringsAsFactors = FALSE),
                   expand.grid(engine = "population", start = c("adapted", "source"), to = c(8, 16),
                               w = 10, g = 14, stringsAsFactors = FALSE))
sign_change <- cbind(sign_plan, t(mapply(function(engine, start, to, w, g) {
  top <- lags(engine, start, to, w, g)
  c(ci_diff(top, lags(engine, start, 1, w, g)), collapsed = mean(top > 0.5))
}, sign_plan$engine, sign_plan$start, sign_plan$to, sign_plan$w, sign_plan$g)))
rownames(sign_change) <- NULL
reached <- part("sign_individuals")
reached <- mean(reached$g[reached$species == 16 & reached$w == 10])
fell <- function(start) as.numeric(lags("population", start, 8, 10) > 0.5)
start_effect <- ci_diff(fell("source"), fell("adapted"))
row_of <- function(engine, start, to, w, g = 6) {
  sign_change[sign_change$engine == engine & sign_change$start == start & sign_change$to == to &
                sign_change$w == w & sign_change$g == g, ]
}
verdict_sign <- c(
  S1 = all(vapply(names(sign), function(e) {
    row_of(e, "adapted", 8, 10)$high < 0 && row_of(e, "adapted", 8, Inf)$low > 0
  }, NA)),
  S2 = start_effect[["low"]] > 0 && row_of("individuals", "source", 8, 10)$collapsed <= 0.01,
  S3 = row_of("population", "adapted", 16, 10)$collapsed >= 0.95 &&
    all(vapply(c("adapted", "source"), function(z) {
      row_of("population", z, 16, 10, 14)$collapsed <= 0.05 &&
        row_of("population", z, 16, 10, 14)$high < 0 &&
        row_of("individuals", z, 16, 10)$collapsed <= 0.05
    }, NA)) && abs(reached - 14) <= 1)

# Verdicts ----
get <- function(engine, set, w, to) supply[supply$engine == engine & supply$set == set &
                                             supply$w == w & supply$to == to, ]
both <- function(f) f("population") && f("individuals")
ordered <- threshold[order(threshold$w), ]
verdict <- c(
  E1 = all(diff(ordered$crossing) > 0) && ordered$high[1] < ordered$low[nrow(ordered)] &&
    all(e1 <= 0.03),
  E2 = both(function(e) get(e, "total", 20, 16)$high < 0 && get(e, "total", 10, 16)$high < 0) &&
    all(e2_fit["total"] >= 0.95),
  E3 = both(function(e) get(e, "each", Inf, 8)$low > 0 && get(e, "each", 10, 8)$high < 0),
  E4 = all(stable$stable >= 0.9) && e4[["states"]] >= 0.95,
  E5 = max(abs(drift$share - drift$theory_share)) <= 0.03 &&
    max(abs(drift$lag - drift$theory_lag)[drift$dist > 0]) <= 0.03,
  E6 = e6[3, "low"] > 0 && e6[4, "high"] < 0)
options(width = 140)
print_all <- function(x) print(as.data.frame(lapply(as.data.frame(x), function(v) {
  if (is.numeric(v)) round(v, 3) else v
})), row.names = FALSE)
cat("\nE1\n"); print_all(threshold); print(round(e1, 3))
cat("\nE2, E3\n"); print_all(supply); print(round(e2_fit, 3)); print_all(individual_cells)
cat("\nE4\n"); print_all(stable); print_all(by_state); print(round(e4, 3))
cat("\nE5\n"); print_all(drift)
cat("\nE6\n"); print(round(e6, 3))
cat("\n"); print(verdict)
cat("\nS\n"); print_all(sign_change)
print(round(c(start_effect, g_reached = reached), 3)); print(verdict_sign)
if (!pilot) {
  routes <- part("routes")                     # exploratory, no criterion
  rownames(routes) <- NULL
  # post hoc, after E3 failed: islands where the dominant ends closer to the sources (lag > 0.5)
  collapse <- do.call(rbind, lapply(split(trait$supply, trait$supply[c("set", "species", "w")]),
                                    function(z) {
    fell <- z$lag > 0.5
    data.frame(z[1, c("set", "species", "w")], n = nrow(z), collapsed = sum(fell),
               lag_others = if (all(fell)) NA else mean(z$lag[!fell]))
  }))
  start <- do.call(rbind, lapply(split(part("start"), ~ species + w), function(z) {
    data.frame(z[1, c("species", "w")], t(ci(z$lag)), collapsed = sum(z$lag > 0.5), n = nrow(z))
  }))
  saveRDS(list(threshold = threshold, threshold_cells = cells, threshold_fit = e1, supply = supply,
               supply_cells = supply_cells, supply_fit = e2_fit, individuals = individual_cells,
               stable = stable, by_state = by_state, states_fit = e4, drift = drift, mutation = e6,
               routes = routes, collapse = collapse, start = start,
               sign_change = sign_change, start_effect = start_effect, g_reached = reached,
               verdict_sign = verdict_sign,
               verdict = verdict), "data-raw/genetic_dilution_extensions.rds")
}

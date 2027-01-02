# Genetic dilution: predictions for the robustness run of the sign map, from the parameters alone.
# Design and criteria: dev/criterios-diluicao-robustez.md. No random numbers here.
#
#   Rscript data-raw/genetic_dilution_robustness_theory.R        CORES
#
# Recursion of the whole distribution of breeding values, without drift, for the dominant species
# and the k - 1 others (all alike). Same life cycle as run_island() in genetic_dilution_map.R.
# First compared with the map already run, then applied to the new settings.
# Writes data-raw/genetic_dilution_robustness_theory.rds.

# Settings ----
cores <- as.integer(Sys.getenv("CORES", "14"))
lines <- readLines("data-raw/genetic_dilution_map.R")
eval(parse(text = lines[seq_len(grep("^# One island", lines) - 1)]))
cores <- as.integer(Sys.getenv("CORES", "14"))
settings <- expand.grid(sigma2 = c(50, 100, 200), d = c(0.1, 0.5))
grid_step <- 0.5
a <- seq(-25, 45, by = grid_step)   # breeding values
z <- seq(-45, 65, by = grid_step)   # phenotypes

# One island, deterministic ----
e_mat <- outer(z, a, function(z, a) stats::dnorm(z - a, 0, sqrt(var_e))) * grid_step
mid <- seq(min(a), max(a), by = grid_step / 2)
s_mat <- outer(a, mid, function(a, m) stats::dnorm(a - m, 0, sqrt(var_g / 2)))
predict_island <- function(form, width, height, k, flow, dist, sigma2, d) {
  effect <- if (form == "none") matrix(1, length(z), length(z)) else {
    height * outer(z, z, function(me, other) kernels[[form]](other - me, width))
  }
  arrive <- flow * stats::dnorm(a, dist, sqrt(var_g))
  p <- cbind(300 * stats::dnorm(a, 0, sqrt(var_g)), 0 * a)   # numbers by breeding value
  others <- c(1, k - 1)
  for (t in seq_len(n_steps)) {
    crowd <- alpha_intra * effect %*% (e_mat %*% (p %*% others)) * grid_step
    f <- r_max * exp(-z^2 / (2 * sigma2)) / (1 + crowd)
    by_a <- drop(crossprod(e_mat, f))
    for (i in seq_len(1 + (k > 1))) {
      q <- p[, i] * by_a
      total <- sum(q) * grid_step
      born <- if (total > 0) {
        pair <- stats::convolve(q, rev(q), type = "open")
        drop(s_mat %*% (pair / sum(pair)))
      } else 0
      p[, i] <- (1 - d) * total * born + arrive
    }
  }
  n <- colSums(p) * grid_step
  top <- if (k > 1) which.max(n) else 1
  lag <- sum(a * p[, top]) / sum(p[, top])
  c(lag = lag / dist, n = n[top], g = sum((a - lag)^2 * p[, top]) / sum(p[, top]))
}

# All settings ----
plan <- merge(merge(expand.grid(species = species, immigrants = flows, dist = dists), forms),
              settings)
done <- parallel::mclapply(seq_len(nrow(plan)), function(i) {
  with(plan[i, ], predict_island(form, width, height, species, immigrants, dist, sigma2, d))
}, mc.cores = cores)
plan <- cbind(plan, do.call(rbind, done))
keys <- c("form", "level", "immigrants", "dist", "sigma2", "d")
one <- plan[plan$species == 1, c(keys, "lag", "n", "g")]
pred <- merge(plan[plan$species > 1, c(keys, "species", "lag")], one, by = keys,
              suffixes = c("", "_one"))
pred$change <- pred$lag - pred$lag_one
saveRDS(pred, "data-raw/genetic_dilution_robustness_theory.rds")

# Against the map already run ----
map <- readRDS("data-raw/genetic_dilution_map.rds")$effect
old <- merge(map, pred[pred$sigma2 == 100 & pred$d == 0.1, ],
             by.x = c("form", "level", "flow", "dist", "species"),
             by.y = c("form", "level", "immigrants", "dist", "species"), suffixes = c("", "_pred"))
stopifnot(nrow(old) == nrow(map))
ok <- old$adapted & old$observed != "unclear"
near <- old$form %in% c("none", "gaussian", "flat", "peaked")
old$sign <- ifelse(old$change_pred < 0, "helps", "harms")
cat("signs, by distance", mean((old$sign == old$observed)[ok & near]), "of", sum(ok & near),
    " one-sided", mean((old$sign == old$observed)[ok & !near]), "of", sum(ok & !near), "\n")
cat("lag with one species, R2", 1 - sum((old$lag - old$lag_one)^2) /
      sum((old$lag - mean(old$lag))^2), " change, r", stats::cor(old$change, old$change_pred), "\n")
options(width = 150)
print(old[ok & old$sign != old$observed, c("form", "level", "flow", "dist", "species", "change",
                                           "change_pred", "lag", "lag_one")], digits = 2)

# New settings ----
pred$state <- ifelse(pred$lag_one > 0.5, "maladapted", ifelse(pred$change < 0, "helps", "harms"))
some <- pred[pred$form %in% c("none", "gaussian", "peaked") & pred$species == 8, ]
print(stats::ftable(table(some$sigma2, some$d, some$dist, round(some$immigrants, 1), some$state)))

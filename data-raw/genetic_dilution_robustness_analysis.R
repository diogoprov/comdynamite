# Genetic dilution: does the sign map hold under other strengths of selection and other growth?
# Criteria R1 to R5 in dev/criterios-diluicao-robustez.md. Written before the run.
#
#   Rscript data-raw/genetic_dilution_robustness_analysis.R        TEST=1, JOBS as in the run
#
# Reads the islands of genetic_dilution_robustness.R and the predictions of
# genetic_dilution_robustness_theory.R. Writes data-raw/genetic_dilution_robustness.rds.

# Settings ----
test <- Sys.getenv("TEST", "0") == "1"
runs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      if (test) "robustness_test" else "robustness")
# the kernels and parameters of the run, and predict_effect() of the analysis of the map
lines <- readLines("data-raw/genetic_dilution_map.R")
Sys.setenv(JOBS = tempdir())
eval(parse(text = lines[seq_len(grep("^# One island", lines) - 1)]))
lines <- readLines("data-raw/genetic_dilution_map_analysis.R")
from <- grep("^predict_effect <- ", lines)
eval(parse(text = lines[from:(from - 1 + grep("^}", lines[from:length(lines)])[1])]))
files <- file.path(runs_dir, paste0("setting_", 1:5, ".rds"))
runs <- do.call(rbind, lapply(files, readRDS))
stopifnot(!is.na(runs$lag), !is.na(runs$n))
keys <- c("sigma2", "d", "form", "level", "flow", "dist")

# Observed change, from 1 to 4 and to 8 species ----
effect <- do.call(rbind, lapply(split(runs, runs[keys], drop = TRUE), function(z) {
  base <- z[z$species == 1, ]
  sigma2 <<- z$sigma2[1]   # predict_effect() reads it from the global environment
  p <- predict_effect(z$form[1], z$width[1], z$height[1], z$flow[1], z$dist[1], mean(base$lag),
                      mean(base$n), mean(base$g))
  do.call(rbind, lapply(c(4, 8), function(k) {
    top <- z$lag[z$species == k]
    half <- 1.96 * sqrt(stats::var(base$lag) / nrow(base) + stats::var(top) / length(top))
    value <- mean(top) - mean(base$lag)
    data.frame(z[1, keys], species = k, change = value, low = value - half, high = value + half,
               lag = mean(base$lag), n = mean(base$n), g = mean(base$g),
               one_collapsed = mean(base$lag > 0.5), collapsed = mean(top > 0.5),
               condition = if (p[["load"]] + p[["selection"]] < 0) "helps" else "harms")
  }))
}))
rownames(effect) <- NULL
theory <- readRDS("data-raw/genetic_dilution_robustness_theory.rds")
names(theory)[names(theory) == "immigrants"] <- "flow"
names(theory)[names(theory) == "change"] <- "change_theory"
n_cells <- nrow(effect)
# the immigrants are 1.6 / 0.9 and so on in both, matched after rounding
effect$flow <- round(effect$flow, 6)
theory$flow <- round(theory$flow, 6)
effect <- merge(effect, theory[c(keys, "species", "lag_one", "change_theory")],
                by = c(keys, "species"))
stopifnot(nrow(effect) == n_cells)
effect$recursion <- ifelse(effect$change_theory < 0, "helps", "harms")
effect$observed <- ifelse(effect$high < 0, "helps", ifelse(effect$low > 0, "harms", "unclear"))
effect$adapted <- effect$one_collapsed <= 0.5
clear <- effect[effect$adapted & effect$observed != "unclear", ]

# R1 and R2. Signs predicted by the recursion and by the analytical condition ----
cuts <- c(0.1, 0.2, 0.4, 0.6, 0.8, 0.95, 1.1)
rule <- vapply(cuts, function(x) mean((clear$level < x) == (clear$observed == "helps")), 0)
accuracy <- c(recursion = mean(clear$recursion == clear$observed),
              condition = mean(clear$condition == clear$observed), best_rule = max(rule))

# R3. The recursion in each setting ----
clear$right <- clear$recursion == clear$observed
clear$right_condition <- clear$condition == clear$observed
by_setting <- stats::aggregate(cbind(right, right_condition, n = 1) ~ sigma2 + d, clear, sum)
by_setting$share <- by_setting$right / by_setting$n
counted <- by_setting$n >= 20

# R4. Level at which the sign changes, with 8 species ----
# Interpolated as in the map (M5), with `none` as the level 1 of every form. 0 if more species
# harm at every level. Only where the dominant species is adapted at every level, in both growths
eight <- effect[effect$species == 8, ]
crossing <- do.call(rbind, lapply(c("gaussian", "peaked"), function(f) {
  some <- eight[eight$form %in% c(f, "none"), ]
  do.call(rbind, lapply(split(some, some[c("sigma2", "d", "flow", "dist")], drop = TRUE),
                        function(z) {
    z <- z[order(z$level), ]
    up <- which(z$change[-1] > 0 & z$change[-nrow(z)] <= 0)[1]
    at <- if (!all(z$adapted)) NA else if (all(z$change > 0)) 0 else if (is.na(up)) NA else {
      z$level[up] - z$change[up] * diff(z$level[up + 0:1]) / diff(z$change[up + 0:1])
    }
    data.frame(form = f, z[1, c("sigma2", "d", "flow", "dist")], crossing = at)
  }))
}))
growth <- merge(crossing[crossing$d == 0.1, -3], crossing[crossing$d == 0.5, -3],
                by = c("form", "sigma2", "flow", "dist"), suffixes = c("_fast", "_slow"))
growth <- growth[stats::complete.cases(growth), ]
growth$shift <- growth$crossing_slow - growth$crossing_fast
not_higher <- mean(growth$shift <= 0)
lower <- mean(growth$shift < 0)

# R5. Where the dominant species stays adapted ----
one <- unique(effect[c(keys, "lag_one", "one_collapsed")])
far <- one[one$lag_one < 0.4 | one$lag_one > 0.6, ]
state_right <- mean((far$lag_one > 0.6) == (far$one_collapsed > 0.5))

verdict <- c(R1 = accuracy[["recursion"]] >= 0.95 &&
               accuracy[["recursion"]] > accuracy[["best_rule"]],
             R2 = accuracy[["condition"]] >= 0.9, R3 = all(by_setting$share[counted] >= 0.9),
             R4 = not_higher >= 0.9 && lower > 0.5, R5 = state_right >= 0.95)

# Report ----
options(width = 140)
print(round(accuracy, 3))
print(table(observed = effect$observed, adapted = effect$adapted))
print(by_setting, digits = 3)
cat("\nWrong, recursion or condition\n")
print(clear[!clear$right | !clear$right_condition,
            c(keys, "species", "change", "low", "high", "change_theory", "recursion",
              "condition")], digits = 2, row.names = FALSE)
cat("\n")
print(growth, digits = 2, row.names = FALSE)
cat("not higher", not_higher, " lower", lower, "of", nrow(growth), "\n")
cat("state right", state_right, "of", nrow(far), "\n")
between_4_6 <- one[one$lag_one >= 0.4 & one$lag_one <= 0.6, ]
cat("predicted lag 0.4 to 0.6: state right in", sum((between_4_6$lag_one > 0.5) ==
      (between_4_6$one_collapsed > 0.5)), "of", nrow(between_4_6), "\n")
fine <- effect[effect$adapted, ]
cat("change, r with the recursion", stats::cor(fine$change, fine$change_theory),
    " lag with one species, r", stats::cor(one$lag_one,
      effect$lag[match(do.call(paste, one[keys]), do.call(paste, effect[keys]))]), "\n")
print(verdict)
if (!test) {
  saveRDS(list(effect = effect, accuracy = accuracy, by_setting = by_setting, growth = growth,
               state_right = state_right, verdict = verdict),
          "data-raw/genetic_dilution_robustness.rds")
}

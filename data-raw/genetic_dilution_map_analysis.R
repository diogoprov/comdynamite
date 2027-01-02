# Analysis of genetic_dilution_map.R. Criteria: dev/criterios-diluicao-mapa.md.
#
#   Rscript data-raw/genetic_dilution_map_analysis.R       PILOT=1 for the pilot
#
# Writes data-raw/genetic_dilution_map.rds (not in the pilot).

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"), if (pilot) "map_pilot" else "map")
# the kernels and the parameters, from the script of the run, up to its first simulation
lines <- readLines("data-raw/genetic_dilution_map.R")
eval(parse(text = lines[seq_len(grep("^# One island", lines) - 1)]))
map <- readRDS(file.path(jobs_dir, "dilution_map.rds"))$runs
by_cell <- c("form", "level", "width", "height", "flow", "dist")

# Predicted sign, from the islands with one species ----
# Change of the lag x per unit of competition received from a few maladapted species:
#   load       fewer residents, so more gene flow per resident: m (1 - x (1 - s) - shift) / N
#   selection  the mean moves away from the newcomers: (1 - m) G (alpha / L) slope / D
# `shift` is the move of the mean per step due to competition inside the species (0 if symmetric)
predict_effect <- function(form, width, height, flow, dist, lag, n, g) {
  m <- flow / n
  width_s <- sigma2 + g + var_e
  s <- g / width_s
  gap <- dist * (1 - lag)
  v_own <- 2 * (g + var_e)
  v_new <- g + var_e + var_g + var_e
  at <- function(u, v) height * between(form, width, u, v)
  slope <- function(u, v) (at(u + 0.01, v) - at(u - 0.01, v)) / 0.02
  load_l <- 1 + alpha_intra * n * at(0, v_own)
  shift <- g * alpha_intra * n * slope(0, v_own) / load_l / dist
  load <- (m * (1 - lag * (1 - s) - shift) - (1 - m) * shift) / n
  selection <- (1 - m) * g * alpha_intra / load_l * slope(gap, v_new) / at(gap, v_new) / dist
  c(load = load, selection = selection, log_ratio = log(max(-selection, 1e-12) / max(load, 1e-12)))
}
one <- stats::aggregate(cbind(lag, n, g) ~ form + level + width + height + flow + dist,
                        map[map$species == 1, ], mean)
one <- cbind(one, t(mapply(predict_effect, one$form, one$width, one$height, one$flow, one$dist,
                           one$lag, one$n, one$g)))
one$predicted <- ifelse(one$load + one$selection < 0, "helps", "harms")

# Observed change, from 1 to 4 and to 8 species ----
effect <- do.call(rbind, lapply(split(map, map[by_cell], drop = TRUE), function(z) {
  base <- z$lag[z$species == 1]
  do.call(rbind, lapply(c(4, 8), function(k) {
    top <- z$lag[z$species == k]
    half <- 1.96 * sqrt(stats::var(base) / length(base) + stats::var(top) / length(top))
    value <- mean(top) - mean(base)
    data.frame(z[1, by_cell], species = k, change = value, low = value - half, high = value + half,
               collapsed = mean(top > 0.5), one_collapsed = mean(base > 0.5))
  }))
}))
rownames(effect) <- NULL
effect <- merge(effect, one[c("form", "level", "flow", "dist", "lag", "g", "log_ratio",
                              "predicted")])
effect$observed <- ifelse(effect$high < 0, "helps", ifelse(effect$low > 0, "harms", "unclear"))
effect$right <- effect$observed == effect$predicted

# M1 and M2. Is the predicted sign right? ----
by_distance <- c("none", "gaussian", "flat", "peaked")
effect$adapted <- effect$one_collapsed <= 0.5  # with one species the dominant stays adapted
clear <- effect[effect$observed != "unclear" & effect$adapted, ]
near <- clear[clear$form %in% by_distance, ]
# the best rule that looks only at the competition left at 15 units, its cut chosen on these data
cuts <- c(0.1, 0.2, 0.4, 0.6, 0.8, 0.95, 1.1)
rule <- vapply(cuts, function(x) mean((near$level < x) == (near$observed == "helps")), 0)
accuracy <- c(theory = mean(near$right), best_rule = max(rule),
              one_sided = mean(clear$right[!clear$form %in% by_distance]))
by_form <- stats::aggregate(cbind(right, n = 1) ~ form, clear, sum)

# M3. Same sign with 4 and with 8 species ----
pairs <- merge(clear[clear$species == 4, c("form", "level", "flow", "dist", "observed")],
               clear[clear$species == 8, c("form", "level", "flow", "dist", "observed")],
               by = c("form", "level", "flow", "dist"))
same_sign <- mean(pairs$observed.x == pairs$observed.y)

# M4. Narrow competition helps, whatever its form ----
narrow <- effect[effect$form %in% by_distance & effect$level <= 0.3, ]
narrow_helps <- mean(narrow$observed == "helps")

# M5. More immigrants, narrower competition needed ----
# `none` is the level 1 of every form
top_level <- effect[effect$species == 8 & effect$form == "none", ]
some <- effect[effect$species == 8 & effect$form %in% setdiff(by_distance, "none"), ]
crossing <- do.call(rbind, lapply(split(some, some[c("form", "flow", "dist")]), function(z) {
  z <- rbind(z, top_level[top_level$flow == z$flow[1] & top_level$dist == z$dist[1], ])
  z <- z[order(z$level), ]
  up <- which(z$change[-1] > 0 & z$change[-nrow(z)] <= 0)[1]
  at <- if (is.na(up)) NA else {
    z$level[up] - z$change[up] * diff(z$level[up + 0:1]) / diff(z$change[up + 0:1])
  }
  data.frame(form = z$form[1], dist = z$dist[1], flow = z$flow[1], crossing = at)
}))
falls <- vapply(split(crossing, crossing[c("form", "dist")]), function(z) {
  isTRUE(all(diff(z$crossing[order(z$flow)]) < 0))
}, NA)

verdict <- c(M1 = accuracy[["theory"]] >= 0.95 && accuracy[["theory"]] > accuracy[["best_rule"]],
             M2 = accuracy[["one_sided"]] >= 0.85, M3 = same_sign >= 0.95,
             M4 = narrow_helps >= 0.9, M5 = sum(falls) >= 5)
show <- function(x) {
  print(as.data.frame(lapply(x, function(v) if (is.numeric(v)) round(v, 3) else v)),
        row.names = FALSE)
}
options(width = 140)
print(round(accuracy, 3))
show(by_form)
print(table(observed = effect$observed, predicted = effect$predicted, effect$form))
cat("\nWrong\n")
show(clear[!clear$right, c("form", "level", "flow", "dist", "species", "change", "low", "high",
                           "lag", "log_ratio", "predicted")])
cat("\nsame sign", round(same_sign, 3), "of", nrow(pairs), " narrow helps", round(narrow_helps, 3),
    "of", nrow(narrow), "\n")
show(crossing)
print(falls)
print(verdict)
if (!pilot) {
  saveRDS(list(effect = effect, accuracy = accuracy, by_form = by_form, same_sign = same_sign,
               narrow_helps = narrow_helps, crossing = crossing, verdict = verdict),
          "data-raw/genetic_dilution_map.rds")
}

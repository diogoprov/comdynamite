# Analysis of question 10 (coexistence with evolution) by the criteria fixed in
# data-raw/q10_coexistence_evolution.R, which this file does not change.
# Input: the files of JOBS. Output: data-raw/q10_coexistence_evolution.rds and the tables
# printed here. Run from the package root after the simulations.

# Settings ----
jobs_dir <- Sys.getenv("JOBS", "data-raw/q10_jobs")
out_file <- Sys.getenv("OUT", "data-raw/q10_coexistence_evolution.rds")
n_boot <- 2000
min_change <- 0.10   # of the mean of the measure without evolution
share_needed <- 0.8
set.seed(10)         # bootstrap
cells <- expand.grid(dispersal = c(0.001, 0.01, 0.1), landscape = c("implicit", "grid"),
                     environment = c("constant", "fluctuating"), r_max = c("equal", "uneven"),
                     inter = c(1, 0.5), stringsAsFactors = FALSE)
cells$cell <- seq_len(nrow(cells))
parts <- c("baseline", "environment", "competition", "interaction", "storage",
           "density_covariance", "temporal")

# Data ----
files <- list.files(jobs_dir, pattern = "[.]rds$", full.names = TRUE)
res <- lapply(files, readRDS)
inv <- do.call(rbind, lapply(res, `[[`, "invasions"))
full <- do.call(rbind, lapply(res, `[[`, "full"))
cat("communities:", length(files), " invasions:", nrow(inv), " NA in the IGR:",
    sum(!is.finite(inv$igr)), "\n")

# Validity ----
by_comm <- function(ok) {
  comm <- stats::aggregate(ok, inv[c("cell", "rep")], all)
  tapply(comm$x, comm$cell, mean)
}
matched <- merge(inv[inv$h_inv == inv$h_res, ], full, by.x = c("cell", "rep", "species", "h_res"),
                 by.y = c("cell", "rep", "species", "h"))
grows <- matched[matched$igr > 0.005, ]
v4 <- tapply(grows$total > 1, factor(grows$cell, cells$cell), mean)
validity <- data.frame(cell = cells$cell,
                       v1 = c(tapply(inv$sum_error, inv$cell, max)) < 1e-8,
                       v2 = c(by_comm(abs(inv$resident_growth) < 0.01)),
                       v3 = c(by_comm(inv$low > 1e-140 & inv$high < 1e-3)), v4 = c(v4))
validity$valid <- with(validity, v1 & v2 >= 0.95 & v3 >= 0.95 & (is.na(v4) | v4 >= 0.90))
cat("\nVALIDITY: cells valid", sum(validity$valid), "of", nrow(validity), "\n")
print(validity[!validity$valid, ], digits = 3)

# Measures per community ----
measure <- function(d) {
  c(S = mean(d$igr), I = stats::sd(d$igr), M = min(d$igr), all_invade = as.numeric(min(d$igr) > 0),
    naive = mean(d$naive), colMeans(d[parts]))
}
key <- interaction(inv$cell, inv$rep, inv$h_res, inv$h_inv, drop = TRUE)
meas <- do.call(rbind, lapply(split(inv, key), function(d) {
  data.frame(d[1, c("cell", "rep", "h_res", "h_inv")], t(measure(d)))
}))
pick <- function(cell, h_res, h_inv) {
  d <- meas[meas$cell == cell & meas$h_res == h_res & meas$h_inv == h_inv, ]
  d[order(d$rep), ]
}

# mean paired change with a percentile bootstrap over communities
change <- function(to, from, v) {
  d <- to[[v]] - from[[v]]
  boot <- replicate(n_boot, mean(sample(d, replace = TRUE)))
  ci <- unname(stats::quantile(boot, c(0.025, 0.975)))
  ref <- mean(from[[v]])
  counts <- (ci[1] > 0 || ci[2] < 0) && abs(mean(d)) >= min_change * abs(ref)
  data.frame(measure = v, without = ref, change = mean(d), low = ci[1], high = ci[2],
             verdict = if (!counts) "no change" else if (mean(d) > 0) "rises" else "falls")
}
grid <- expand.grid(cell = cells$cell, h2 = c(0.1, 0.5))
changes <- do.call(rbind, Map(function(cell, h2) {
  none <- pick(cell, 0, 0)
  both <- pick(cell, h2, h2)
  stopifnot(identical(none$rep, both$rep))
  rows <- do.call(rbind, lapply(c("S", "I", "M", "all_invade", "naive"), change,
                                to = both, from = none))
  d_parts <- colMeans(both[parts]) - colMeans(none[parts])
  cbind(cell = cell, h2 = h2, rows, main_part = names(which.max(abs(d_parts))))
}, grid$cell, grid$h2))
changes <- merge(merge(changes, cells, by = "cell"), validity[c("cell", "valid")], by = "cell")
use <- changes[changes$valid, ]

# Criteria ----
rule <- function(v, up, down) {
  x <- table(factor(use$verdict[use$measure == v], c("falls", "no change", "rises")))
  share <- x / sum(x)
  answer <- "it depends"
  if (share["falls"] >= share_needed) answer <- down
  if (share["rises"] >= share_needed) answer <- up
  cat(sprintf("%-11s falls %d, no change %d, rises %d of %d: %s\n", v, x[1], x[2], x[3], sum(x),
              answer))
  answer
}
cat("\nCRITERIA\n")
answers <- c(C1 = rule("S", "stabilises", "destabilises"),
             C2 = rule("I", "makes unequal", "equalises"),
             C3a = rule("all_invade", "favours coexistence", "hinders coexistence"),
             C3b = rule("M", "favours coexistence", "hinders coexistence"),
             naive = rule("naive", "stabilises", "destabilises"))
s_rows <- use[use$measure == "S" & use$verdict != "no change", ]
cat("\nC4, main component of the change in S\n")
print(table(s_rows$main_part, s_rows$verdict))
cat("\nVerdicts on S, I and M by factor\n")
for (v in c("S", "I", "M")) {
  d <- use[use$measure == v, ]
  for (f in c("h2", "dispersal", "landscape", "environment", "r_max", "inter")) {
    cat("\n", v, "by", f, "\n")
    print(table(d[[f]], factor(d$verdict, c("falls", "no change", "rises"))))
  }
}

# C5: whose evolution ----
who <- do.call(rbind, Map(function(cell, h2) {
  s <- function(r, i) mean(pick(cell, r, i)$S)
  none <- s(0, 0)
  data.frame(cell = cell, h2 = h2, none = none, residents = s(h2, 0) - none,
             invader = s(0, h2) - none, both = s(h2, h2) - none)
}, grid$cell, grid$h2))
who$interaction <- with(who, both - residents - invader)
who <- merge(merge(who, cells, by = "cell"), validity[c("cell", "valid")], by = "cell")
cat("\nC5, change in S: mean over valid cells\n")
print(stats::aggregate(cbind(none, residents, invader, interaction, both) ~ h2 + inter,
                       who[who$valid, ], mean), digits = 3)

# C6: persistence without invasibility ----
matched$held <- matched$igr < -0.005 & matched$total > 1 & matched$late_growth > -0.001
# the component `environment` would clash with the factor of the same name
matched <- merge(matched[setdiff(names(matched), parts)], cells, by = "cell")
cat("\nC6, share of species that persist and cannot invade\n")
print(stats::aggregate(held ~ h_res + inter + environment, matched, mean), digits = 3)
cat("\nspecies that persist, of 6\n")
full <- merge(full, cells, by = "cell")
rich <- stats::aggregate(cbind(richness = total > 1) ~ cell + rep + h, full, sum)
rich <- merge(rich, cells, by = "cell")
print(stats::aggregate(richness ~ h + inter + dispersal, rich, mean), digits = 3)

saveRDS(list(measures = meas, changes = changes, validity = validity, who = who,
             answers = answers, richness = rich, held = matched[c("cell", "rep", "species",
             "h_res", "igr", "total", "late_growth", "held")], cells = cells), out_file)

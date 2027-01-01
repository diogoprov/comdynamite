# Analysis of genetic_dilution.R. Criteria: dev/criterios-diluicao-genetica.md.
#
#   Rscript data-raw/genetic_dilution_analysis.R       PILOT=1 for the pilot
#
# Writes data-raw/genetic_dilution.rds (not in the pilot).

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("dilution", if (pilot) "_pilot" else ""))
min_size <- 20                 # smaller populations are mostly immigrants of the last step
files <- list.files(jobs_dir, "^job_.*rds$", full.names = TRUE)
d <- do.call(rbind, lapply(files, readRDS))
cat(length(files), "jobs,", sum(is.na(d$lag)), "of", nrow(d), "populations absent at the end\n")
d$m <- d$immigrants / d$size
d$rank <- stats::ave(-d$size, d$job, d$inter, d$island,
                     FUN = function(x) rank(x, ties.method = "first"))
d$dominant <- d$rank == 1

# The reference: lag as a function of m, from islands with one species and competition 1 ----
ref <- d[d$set == "curve" & d$inter == 1, ]
ref <- stats::aggregate(cbind(lm = log(m), lag) ~ focal, ref, mean)
predict_lag <- function(m) stats::approx(ref$lm, ref$lag, log(m), rule = 1)$y
d$predicted <- predict_lag(d$m)
cat("\nReference curve\n")
print(round(cbind(ref, m = exp(ref$lm)), 4), row.names = FALSE)

# D1. Is the lag of every other population the one of the curve? ----
several <- d$set != "curve" & d$species > 1 & !is.na(d$lag)
use <- several & d$size >= min_size & !is.na(d$predicted)
cat("\nPopulations of islands with several species:", sum(several), "; used:", sum(use), "\n")
cells <- stats::aggregate(cbind(lag, predicted) ~ set + species + focal + inter + dominant,
                          d[use, ], mean)
fit <- do.call(rbind, lapply(sort(unique(cells$inter)), function(a) {
  z <- cells[cells$inter == a, ]
  data.frame(inter = a, cells = nrow(z),
             r2 = 1 - sum((z$lag - z$predicted)^2) / sum((z$lag - mean(z$lag))^2),
             bias = mean(z$lag - z$predicted), worst = max(abs(z$lag - z$predicted)))
}))
print(round(fit, 3), row.names = FALSE)

# D2 to D5. Contrasts per job, mean and 95% interval ----
ci <- function(x) {
  x <- x[!is.na(x)]
  c(value = mean(x), low = mean(x) - 1.96 * stats::sd(x) / sqrt(length(x)),
    high = mean(x) + 1.96 * stats::sd(x) / sqrt(length(x)), n = length(x))
}
by_job <- function(keep, v = "lag") {
  tapply(d[[v]][keep], factor(d$job[keep], unique(d$job)), mean, na.rm = TRUE)
}
pick <- function(set, species, total = NA, each = NA, a) {
  amount <- if (!is.na(total)) total / species else each
  d$set == set & d$species == species & abs(d$focal - amount) < 1e-9 & d$inter == a
}
tests <- do.call(rbind, lapply(sort(unique(d$inter), decreasing = TRUE), function(a) {
  total <- function(s) pick("total", s, total = 25.6, a = a)
  each <- function(s) pick("each", s, each = 6.4, a = a)
  split <- function(s, f) pick("split", s, each = f, a = a) & d$sp == 1
  d$even <- predict_lag(25.6 / d$total)
  even <- tapply(d$even[total(16) & d$dominant], factor(d$job[total(16) & d$dominant],
                                                       unique(d$job)), mean)
  out <- rbind(
    "total fixed, dominant, 1 to 16 species" =
      ci(by_job(total(16) & d$dominant) - by_job(total(1))),
    "each fixed, dominant, 1 to 16 species" = ci(by_job(each(16) & d$dominant) - by_job(each(1))),
    "total fixed, 16 species, dominant minus even split" =
      ci(by_job(total(16) & d$dominant) - even),
    "total fixed, 16 species, others minus even split" =
      ci(by_job(total(16) & !d$dominant) - even),
    "focal with 0.4, others in 1 to 15 species" =
      ci(by_job(split(16, 0.4)) - by_job(split(2, 0.4))),
    "focal with 6.4, others in 1 to 15 species" =
      ci(by_job(split(16, 6.4)) - by_job(split(2, 6.4))))
  data.frame(inter = a, contrast = rownames(out), out, row.names = NULL)
}))
cat("\nContrasts of lag\n")
print(cbind(tests[1:2], round(tests[-(1:2)], 3)), row.names = FALSE)
means <- stats::aggregate(cbind(size, m, lag) ~ set + species + focal + inter + dominant,
                          d[d$size > 0 & d$set != "curve", ], mean)
if (!pilot) {
  saveRDS(list(jobs = length(files), reference = ref, fit = fit, cells = cells, tests = tests,
               means = means), "data-raw/genetic_dilution.rds")
}

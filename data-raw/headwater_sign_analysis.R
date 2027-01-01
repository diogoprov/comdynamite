# Analysis of headwater_sign.R. Criteria: dev/criterios-sinal-cabeceira.md.
#
#   Rscript data-raw/headwater_sign_analysis.R       PILOT=1 for the pilot
#
# Writes data-raw/headwater_sign.rds.

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("headwater_sign", if (pilot) "_pilot" else ""))
n_boot <- 2000L
cells <- readRDS(file.path(jobs_dir, "cells.rds"))

# One row per job and cell: differences between the two groups of sites ----
gap <- function(v, up) mean(v[which(up)]) - mean(v[which(!up)])
one_cell <- function(d) {
  imm <- log(d$immigrants)
  dev <- abs(d$env - 50)
  ok <- !is.na(d$up)
  fit <- if (stats::var(d$m) > 0) stats::lm.fit(cbind(1, imm, dev), as.numeric(d$m))
  data.frame(job = d$job[1], cell = d$cell[1], m = mean(d$m), d_m = gap(d$m, d$up),
             d_green = gap(d$m, d$up_green), d_milesi = gap(d$m, d$up_milesi),
             d_imm = gap(imm, d$up), d_dev = gap(dev, d$up),
             d_founded = gap(d$founded, d$up),
             slope_imm = if (is.null(fit)) 0 else fit$coefficients[[2]],
             d_rest = if (is.null(fit)) 0 else gap(fit$residuals[ok], d$up[ok]))
}
files <- list.files(jobs_dir, "^job_.*rds$", full.names = TRUE)
x <- do.call(rbind, parallel::mclapply(files, function(f) {
  d <- readRDS(f)
  do.call(rbind, lapply(split(d, d$cell), one_cell))
}, mc.cores = 8))
jobs <- sort(unique(x$job))
cat(length(jobs), "jobs\n")

# Mean and 95% interval over jobs, per cell ----
wide <- function(v) {
  m <- matrix(NA_real_, length(jobs), nrow(cells))
  m[cbind(match(x$job, jobs), x$cell)] <- x[[v]]
  m
}
d <- wide("d_m")
summarize <- function(m) {
  mu <- colMeans(m, na.rm = TRUE)
  se <- apply(m, 2, stats::sd, na.rm = TRUE) / sqrt(colSums(!is.na(m)))
  cbind(mean = mu, low = mu - 1.96 * se, high = mu + 1.96 * se)
}
tab <- cbind(cells, m = colMeans(wide("m")), summarize(d),
             imm = colMeans(wide("d_imm")), slope = colMeans(wide("slope_imm")),
             rest = colMeans(wide("d_rest")), dev = colMeans(wide("d_dev")),
             founded = colMeans(wide("d_founded")))
print(cbind(tab[1:5], round(tab[-(1:5)], 3)), row.names = FALSE)

# The ladder of competition: mean over environment, pool and dispersal, and relative to M ----
ladder <- do.call(rbind, lapply(unique(cells$network), function(k) {
  do.call(rbind, lapply(unique(cells$inter), function(a) {
    j <- which(cells$network == k & cells$inter == a)
    v <- summarize(matrix(rowMeans(d[, j, drop = FALSE])))
    data.frame(network = k, inter = a, m = mean(wide("m")[, j]), v,
               relative = v[, "mean"] / mean(wide("m")[, j]))
  }))
}))
cat("\nLadder of competition\n")
print(cbind(ladder[1:2], round(ladder[-(1:2)], 3)), row.names = FALSE)

# Shapley decomposition between the two corners, over all the orders of change ----
at <- function(network, env, pool, inter, dispersal) {
  which(cells$network == network & cells$env == env & cells$pool == pool &
          cells$inter == inter & cells$dispersal == dispersal)
}
perms <- function(v) {
  if (length(v) < 2) return(list(v))
  do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
}
orders <- perms(c("network", "env", "pool", "inter"))
split_effect <- function(mu, real, dispersal) {
  ideal <- list(network = "ideal", env = "uniform", pool = 10L, inter = 1)
  field <- list(network = real, env = "placed", pool = 100L, inter = 0.8)
  value <- function(s) mu[at(s$network, s$env, s$pool, s$inter, dispersal)]
  out <- c(network = 0, env = 0, pool = 0, inter = 0)
  for (o in orders) {
    s <- ideal
    for (f in o) {
      before <- value(s)
      s[[f]] <- field[[f]]
      out[f] <- out[f] + value(s) - before
    }
  }
  c(ideal = value(ideal), out / length(orders), field = value(field))
}
set.seed(1)
boot <- replicate(n_boot, sample(length(jobs), replace = TRUE))
effects <- list()
two_pools <- length(unique(cells$pool)) == 2                       # not in the short pilot
for (real in if (two_pools) c("green", "milesi")) {
  for (disp in list(c(0.01, 0.1), 0.01, 0.1)) {              # the first, the mean, is the main one
    both <- function(mu) rowMeans(vapply(disp, function(v) split_effect(mu, real, v), numeric(6)))
    e <- both(colMeans(d))
    b <- apply(boot, 2, function(i) both(colMeans(d[i, ])))
    ci <- apply(b, 1, stats::quantile, c(0.025, 0.975))
    total <- e[["field"]] - e[["ideal"]]
    e <- cbind(effect = e, t(ci), share = e / total)
    e[c("ideal", "field"), "share"] <- NA
    label <- paste(real, paste(disp, collapse = " and "))
    effects[[label]] <- e
    cat("\nFrom the ideal design to", label, "\n")
    print(round(e, 3))
  }
}

# The definition of headwater, on the ideal network ----
i <- which(cells$network == "ideal" & cells$env == "uniform")
definition <- data.frame(cells[i, ], own = summarize(d[, i]),
                         green = summarize(wide("d_green")[, i]),
                         milesi = summarize(wide("d_milesi")[, i]))
cat("\nThe three definitions of headwater on the ideal network\n")
print(cbind(definition[1:5], round(definition[-(1:5)], 3)), row.names = FALSE)

# Post hoc, written after seeing the results: the ladder split by pool, with the slope of M on log
# immigrants and what is left of the contrast after immigrants and distance to the center ----
by_pool <- unique(cells[c("network", "pool", "inter")])
by_pool <- by_pool[order(by_pool$network, by_pool$pool, -by_pool$inter), ]
over <- function(v) {
  summarize(vapply(seq_len(nrow(by_pool)), function(i) {
    j <- cells$network == by_pool$network[i] & cells$pool == by_pool$pool[i] &
      cells$inter == by_pool$inter[i]
    rowMeans(wide(v)[, j, drop = FALSE])
  }, numeric(length(jobs))))
}
by_pool <- data.frame(by_pool, d = over("d_m"), slope = over("slope_imm"), rest = over("d_rest"))
cat("\nPost hoc: ladder by pool\n")
print(cbind(by_pool[1:3], round(by_pool[-(1:3)], 3)), row.names = FALSE)

saveRDS(list(jobs = length(jobs), cells = tab, ladder = ladder, effects = effects,
             definition = definition, post_hoc_by_pool = by_pool),
        "data-raw/headwater_sign.rds")

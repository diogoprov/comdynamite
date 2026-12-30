# Analysis of the two extensions of question 10, by the criteria fixed in data-raw/q10b_run.R.
# Input: the files of data-raw/q10_jobs/b1 and b2. Output: data-raw/q10b_extensions.rds and the
# tables printed here. Run from the package root:
#   Rscript data-raw/q10b_analysis.R

# Settings ----
root <- Sys.getenv("ROOT", "data-raw/q10_jobs")
suffix <- Sys.getenv("SUFFIX", "")
out_file <- Sys.getenv("OUT", "data-raw/q10b_extensions.rds")
n_boot <- 2000
min_change <- 0.10
share_needed <- 0.8
set.seed(10)  # bootstrap
script <- readLines("data-raw/q10b_run.R")
take <- function(name) {  # an object of the study script, from its first line to the next blank
  from <- grep(paste0("^", name, " <- "), script)[1]
  ends <- which(!nzchar(script) | grepl("^[a-z_]+ <- |^if ", script))
  eval(parse(text = script[from:(min(ends[ends > from]) - 1)]), parent.frame())
}

# Data and validity ----
read_stage <- function(stage) {
  assign("stage", stage, envir = globalenv())
  cells <- take("cells")
  settings <- take("settings")
  if (is.null(settings$nu)) settings$nu <- Inf
  if (is.null(settings$genetics)) settings$genetics <- paste0("h", settings$h2)
  cells$cell <- seq_len(nrow(cells))
  settings$setting <- seq_len(nrow(settings))
  files <- list.files(file.path(root, paste0("b", stage, suffix)), "[.]rds$", full.names = TRUE)
  res <- lapply(files, readRDS)
  inv <- do.call(rbind, lapply(res, `[[`, "invasions"))
  full <- do.call(rbind, lapply(res, `[[`, "full"))
  cat("\nSTAGE", stage, " communities", length(files), " NA in the IGR",
      sum(!is.finite(inv$igr)), "\n")
  # the invader of the criteria: `own`, of size 100 if it drifts
  main <- inv$kind == "own" & inv$size %in% c(1, 100)
  v2 <- stats::aggregate(list(v2 = abs(inv$resident_growth) < 0.01), inv[c("cell", "setting")],
                         mean)
  both <- merge(inv[main, ], full, by = c("cell", "rep", "setting", "species"))
  grows <- both[both$igr > 0.005, ]
  v4 <- stats::aggregate(list(v4 = grows$total > 1), grows[c("cell", "setting")], mean)
  validity <- merge(v2, v4, all = TRUE)
  validity$valid <- validity$v2 >= 0.95 & (is.na(validity$v4) | validity$v4 >= 0.90)
  cat("valid", sum(validity$valid), "of", nrow(validity), "\n")
  if (Sys.getenv("ALL_CELLS", "0") == "1") validity$valid <- TRUE  # sensitivity
  print(merge(validity[!validity$valid, ], settings), digits = 3)
  # measures per community, setting and invader
  key <- interaction(inv$cell, inv$rep, inv$setting, inv$kind, inv$size, drop = TRUE)
  meas <- data.frame(inv[!duplicated(key), c("cell", "rep", "setting", "kind", "size")])
  f <- function(v, fun) c(tapply(v, key, fun))[as.character(key[!duplicated(key)])]
  meas$S <- f(inv$igr, mean)
  meas$I <- f(inv$igr, stats::sd)
  meas$M <- f(inv$igr, min)
  meas$all_invade <- as.numeric(meas$M > 0)
  meas$local <- f(inv$local, mean)
  meas$dcov <- f(inv$dcov, mean)
  meas$g_res <- f(inv$g_res, mean)
  dist <- unique(full[c("cell", "rep", "setting", "distance")])
  meas <- merge(meas, dist)
  list(inv = inv, full = full, both = both, meas = meas[order(meas$rep), ], cells = cells,
       settings = settings, validity = validity)
}

# mean paired difference, bootstrap CI and verdict
verdict <- function(to, from) {
  d <- to - from
  boot <- colMeans(matrix(sample(d, length(d) * n_boot, replace = TRUE), length(d)))
  ci <- stats::quantile(boot, c(0.025, 0.975), names = FALSE)
  counts <- (ci[1] > 0 || ci[2] < 0) && abs(mean(d)) >= min_change * abs(mean(from))
  data.frame(from = mean(from), to = mean(to), change = mean(d), low = ci[1], high = ci[2],
             verdict = if (!counts) "no change" else if (mean(d) > 0) "rises" else "falls")
}
# compares setting a with setting b in every cell where both are valid
compare <- function(x, a, b, v, kind = c("own", "own"), size = NULL, transform = identity) {
  pick <- function(q, i, cell) {
    m <- x$meas
    s <- if (!is.null(size)) size[i] else if (is.finite(x$settings$nu[q])) 100 else 1
    m <- m[m$cell == cell & m$setting == q & m$kind == kind[i] & m$size == s, ]
    m[order(m$rep), ]
  }
  ok <- x$validity
  do.call(rbind, lapply(x$cells$cell, function(cell) {
    if (!all(ok$valid[ok$cell == cell & ok$setting %in% c(a, b)])) return(NULL)
    p <- pick(a, 1, cell)
    q <- pick(b, 2, cell)
    stopifnot(nrow(p) > 0, identical(p$rep, q$rep))
    data.frame(cell = cell, a = a, b = b, measure = v,
               verdict(transform(p[[v]]), transform(q[[v]])))
  }))
}
tally <- function(d, label, up = "rises in most", down = "falls in most") {
  n <- table(factor(d$verdict, c("falls", "no change", "rises")))
  share <- n / sum(n)
  answer <- if (share[["rises"]] >= share_needed) up else
    if (share[["falls"]] >= share_needed) down else "it depends"
  cat(sprintf("%-42s falls %3d, no change %3d, rises %3d: %s  (%.3f -> %.3f)\n", label, n[1],
              n[2], n[3], answer, mean(d$from), mean(d$to)))
  data.frame(label = label, falls = n[[1]], same = n[[2]], rises = n[[3]], answer = answer,
             from = mean(d$from), to = mean(d$to))
}
by_factor <- function(d, x, f) {
  d <- merge(d, x$cells)
  for (v in f) print(table(d[[v]], factor(d$verdict, c("falls", "no change", "rises")),
                           dnn = c(v, "")))
}

out <- list()

# Stage 1 ----
x <- read_stage(1)
s <- x$settings
id <- function(omega, selects, h2) which(s$omega == omega & s$selects == selects & s$h2 == h2)
cat("\nD1, evolution against none, same omega\n")
d1 <- list()
for (omega in c(Inf, 20, 10, 5)) for (selects in c(FALSE, TRUE)) {
  if (is.infinite(omega) && selects) next
  for (v in c("S", "I", "M", "all_invade")) {
    d <- do.call(rbind, lapply(c(0.1, 0.5), function(h2) {
      d <- compare(x, id(omega, selects, h2), id(omega, FALSE, 0), v)
      if (!is.null(d)) cbind(d, h2 = h2, omega = omega, selects = selects)
    }))
    d1[[length(d1) + 1]] <- d
    out$tally <- rbind(out$tally, tally(d, sprintf("%s, omega %g, %s", v, omega,
                                                   if (selects) "selects" else "kernel only")))
    if (v == "S" && selects) by_factor(d, x, c("inter", "dispersal", "environment", "r_max"))
  }
}
out$d1 <- do.call(rbind, d1)
cat("\nMeans by omega, competition, h2 and inter\n")
m <- merge(merge(x$meas[x$meas$kind == "own", ], x$settings), x$cells)
m <- merge(m, x$validity[c("cell", "setting", "valid")])
means <- stats::aggregate(cbind(S, M, all_invade, local, dcov, distance) ~ h2 + selects + omega +
                            inter, m[m$valid, ], mean)
print(means, digits = 3)
out$means1 <- means
cat("\nD2, selection by competition against the kernel only\n")
pairs <- expand.grid(h2 = c(0.1, 0.5), omega = c(20, 10, 5))
both <- function(v, omegas, a = c("own", "own")) do.call(rbind, Map(function(h2, omega) {
  compare(x, id(omega, TRUE, h2), id(omega, FALSE, h2), v)
}, pairs$h2[pairs$omega %in% omegas], pairs$omega[pairs$omega %in% omegas]))
for (omega in c(20, 10, 5)) for (v in c("S", "M", "all_invade")) {
  out$tally <- rbind(out$tally, tally(both(v, omega), sprintf("D2 %s, omega %g", v, omega)))
}
cat("\nD3, the change in S goes up as the kernel narrows\n")
d <- out$d1[out$d1$measure == "S" & out$d1$selects, ]
wide <- stats::reshape(d[c("cell", "h2", "omega", "change")], direction = "wide",
                       idvar = c("cell", "h2"), timevar = "omega")
up <- wide$change.10 > wide$change.20 & wide$change.5 > wide$change.10
cat("ordered in", sum(up, na.rm = TRUE), "of", sum(!is.na(up)), "\n")
out$d3 <- wide
cat("\nD4, distance between the species of a site\n")
for (omega in c(20, 10, 5)) out$tally <- rbind(out$tally, tally(both("distance", omega),
                                                              sprintf("D4, omega %g", omega)))
cat("\nD5, invader that starts at the environment of the site\n")
for (omega in c(Inf, 20, 10, 5)) {
  d <- do.call(rbind, lapply(c(0.1, 0.5), function(h2) {
    q <- id(omega, is.finite(omega), h2)
    compare(x, q, q, "S", c("adapted", "own"))
  }))
  out$tally <- rbind(out$tally, tally(d, sprintf("D5 S, omega %g", omega)))
}
cat("\nResidents' part (invader without evolution against no evolution), and invader's\n")
who <- merge(merge(x$meas[x$meas$kind != "adapted", ], x$settings), x$cells)
print(stats::aggregate(S ~ kind + h2 + selects + omega + inter, who, mean), digits = 3)
out$who <- stats::aggregate(S ~ kind + h2 + selects + omega + inter, who, mean)
held <- function(x) {
  b <- merge(merge(x$both, x$settings), x$cells)
  b$held <- b$igr < -0.005 & b$total > 1 & b$late_growth > -0.001
  b$persists <- b$total > 1
  b
}
cat("\nD6, persist and cannot invade; persist\n")
b <- held(x)
out$d6 <- stats::aggregate(cbind(held, persists) ~ h2 + selects + omega + inter, b, mean)
print(out$d6, digits = 3)
out$validity1 <- x$validity

# Stage 2 ----
x <- read_stage(2)
s <- x$settings
id <- function(omega, genetics, nu) which(s$omega == omega & s$genetics == genetics & s$nu == nu)
gen <- c("h0.1", "h0.5", "vm0.01", "vm0.1")
cat("\nE1 and E5, evolution against none\n")
for (omega in c(Inf, 10)) for (nu in c(Inf, 1, 0.1)) for (g in list(gen[1:2], gen[3:4])) {
  for (v in c("S", "M", "all_invade")) {
    d <- do.call(rbind, lapply(g, function(k) compare(x, id(omega, k, nu), id(omega, "none", Inf), v)))
    out$tally <- rbind(out$tally, tally(d, sprintf("%s, omega %g, Ne/N %g, %s", v, omega, nu,
                                                   if (g[1] == "h0.1") "constant G" else "dynamic G")))
    if (v == "S" && nu == 0.1 && g[1] != "h0.1") by_factor(d, x, c("inter", "dispersal"))
  }
}
m <- merge(merge(x$meas, x$settings), x$cells)
m <- merge(m, x$validity[c("cell", "setting", "valid")])
out$means2 <- stats::aggregate(cbind(S, M, all_invade, g_res, distance) ~ size + nu + genetics + omega +
                                 inter, m[m$valid & m$kind == "own", ], mean)
cat("\nMeans\n")
print(out$means2[out$means2$size %in% c(1, 100), ], digits = 3)
# |change in S| of setting a against that of b, both from no evolution
weaker <- function(a, b, none, size = NULL) {
  ok <- x$validity
  do.call(rbind, lapply(x$cells$cell, function(cell) {
    if (!all(ok$valid[ok$cell == cell & ok$setting %in% c(a, b, none)])) return(NULL)
    get <- function(q, z) {
      if (is.infinite(s$nu[q])) z <- 1
      d <- x$meas[x$meas$cell == cell & x$meas$setting == q & x$meas$kind == "own" &
                    x$meas$size == z, ]
      d$S[order(d$rep)]
    }
    z <- if (is.null(size)) c(100, 100) else size
    base <- get(none, 1)
    # sign of the reference effect, so that "falls" is a weaker effect in the same direction
    sg <- sign(mean(get(b, z[2]) - base))
    data.frame(cell = cell, a = a, b = b,
               verdict(sg * (get(a, z[1]) - base), sg * (get(b, z[2]) - base)))
  }))
}
cat("\nE2, effect of evolution on S with Ne/N 0.1 against Inf; E3, dynamic against constant G;",
    "E4, invader of 10 against 1000 (falls = weaker)\n")
for (omega in c(Inf, 10)) {
  none <- id(omega, "none", Inf)
  for (k in gen) out$tally <- rbind(out$tally, tally(weaker(id(omega, k, 0.1), id(omega, k, Inf), none),
                                                     sprintf("E2, omega %g, %s", omega, k)))
  for (k in gen[3:4]) out$tally <- rbind(out$tally, tally(weaker(id(omega, k, Inf), id(omega, "h0.5", Inf),
                                                                none), sprintf("E3, omega %g, %s", omega, k)))
  for (k in gen) out$tally <- rbind(out$tally, tally(weaker(id(omega, k, 0.1), id(omega, k, 0.1), none,
                                                           c(10, 1000)), sprintf("E4, omega %g, %s", omega, k)))
}
cat("\nV5, median SD of the IGR among copies\n")
dr <- merge(x$inv[x$inv$size > 1, ], x$settings)
print(stats::aggregate(sd_copies ~ size + nu + genetics + omega, dr, stats::median), digits = 2)
cat("\nPersist and cannot invade (invader of 100); persist\n")
b <- held(x)
out$d6_2 <- stats::aggregate(cbind(held, persists) ~ genetics + nu + omega + inter, b, mean)
print(out$d6_2, digits = 3)
out$validity2 <- x$validity
saveRDS(out, out_file)

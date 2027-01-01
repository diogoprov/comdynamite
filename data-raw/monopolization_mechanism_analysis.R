# Analysis of monopolization_mechanism.R. Criteria: dev/criterios-mecanismo-monopolizacao.md.
#
#   Rscript data-raw/monopolization_mechanism_analysis.R       PILOT=1 for the pilot
#
# Writes data-raw/monopolization_mechanism.rds (not in the pilot).
source("data-raw/mono_engine.R")

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("mechanism", if (pilot) "_pilot" else ""))
n_boot <- as.integer(Sys.getenv("BOOT", "1000"))
cores <- as.integer(Sys.getenv("CORES", "8"))
read_part <- function(name) {
  files <- list.files(jobs_dir, paste0("^", name, "_[0-9]+.rds$"), full.names = TRUE)
  do.call(rbind, parallel::mclapply(files, function(f) readRDS(f)[[name]], mc.cores = cores))
}
ci <- function(b) stats::quantile(b, c(0.025, 0.975), names = FALSE, na.rm = TRUE)
perms <- function(v) {
  if (length(v) < 2) return(list(v))
  do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
}
# Shapley value of each element of `parts` for value(set), a function of a set of names
shapley <- function(parts, value) {
  out <- stats::setNames(numeric(length(parts)), parts)
  orders <- perms(parts)
  for (o in orders) {
    for (i in seq_along(o)) out[o[i]] <- out[o[i]] + value(o[seq_len(i)]) - value(o[seq_len(i - 1)])
  }
  out / length(orders)
}

# Networks ----
cells <- readRDS(file.path(jobs_dir, "cells.rds"))$networks
d <- read_part("networks")
empty <- d$size == 0
cat(length(unique(d$job)), "jobs of networks;", sum(empty), "empty sites of", nrow(d), "left out\n")
d <- d[!empty, ]
# three gates: the best species is absent, it is blocked by the residents as they are, and it would
# not be if they had their original optima; M is the product of the three
d$absent <- d$share_b < share_rare & log((1 - cells$dispersal[d$cell]) * d$r_b) > igr_min
d$blocked <- d$igr < igr_min
stopifnot(!any(d$m & !(d$absent & d$blocked)))
# above or below the median of immigrants in the same landscape and cell
key <- paste(d$job, d$cell)
d$x <- log2(d$immigrants) - stats::ave(log2(d$immigrants), key)
d$high <- d$immigrants > stats::ave(d$immigrants, key, FUN = stats::median)

# One cell, from counts per job, so that the bootstrap over jobs is fast ----
# change of M between low and high immigrants, split among the gates and, for the second one, among
# the components of the load. A component is switched off by taking away its trend on immigrants.
terms <- c("packing", "subsidy", "adaptation")
sets <- lapply(0:7, function(k) terms[bitwAnd(k, c(1, 2, 4)) > 0])
name_set <- function(s) paste0("s_", paste(terms[terms %in% s], collapse = "_"))
cell_counts <- function(z) {
  dd <- cells$dispersal[z$cell[1]]
  cc <- cells$inter[z$cell[1]]
  lg <- cbind(packing = log(z$packing), subsidy = log(z$subsidy), adaptation = log(z$r_bar))
  slope <- colSums(lg * z$x) / sum(z$x^2)
  out <- data.frame(n = 1, a = z$absent, ab = z$absent & z$blocked, m = z$m)
  for (s in sets) {                            # the terms in s keep their trend, the others lose it
    off <- !terms %in% s
    k <- exp(lg - outer(z$x, slope * off))
    load <- 1 + k[, "packing"] * (k[, "subsidy"] * (1 - dd) * k[, "adaptation"] - 1)
    out[[name_set(s)]] <- z$absent & log((1 - dd) * z$r_b / load) < igr_min
  }
  out$n_eff <- z$s_eff
  out$log_load <- log(z$load)
  rowsum(as.matrix(out) + 0, paste(z$job, z$high), reorder = TRUE)
}
split_m <- function(lo, hi) {
  # conditional probabilities of each gate
  p <- function(v) c(absent = v[["a"]] / v[["n"]], blocked = v[["ab"]] / v[["a"]],
                     founders = v[["m"]] / v[["ab"]])
  pl <- p(lo); ph <- p(hi)
  pl[is.na(pl)] <- ph[is.na(pl)]; ph[is.na(ph)] <- pl[is.na(ph)]
  pl[is.na(pl)] <- ph[is.na(ph)] <- 0
  gates <- shapley(names(pl), function(s) prod(ifelse(names(pl) %in% s, ph, pl)))
  block <- shapley(terms, function(s) {
    k <- name_set(s)
    hi[[k]] / max(hi[["a"]], 1) - lo[[k]] / max(lo[["a"]], 1)
  })
  c(m_low = lo[["m"]] / lo[["n"]], change = hi[["m"]] / hi[["n"]] - lo[["m"]] / lo[["n"]], gates,
    d_blocked = ph[["blocked"]] - pl[["blocked"]], block,
    d_species = hi[["n_eff"]] / hi[["n"]] - lo[["n_eff"]] / lo[["n"]],
    d_log_load = hi[["log_load"]] / hi[["n"]] - lo[["log_load"]] / lo[["n"]])
}
jobs <- sort(unique(d$job))
counts <- parallel::mclapply(split(d, d$cell), function(z) {
  m <- cell_counts(z)
  side <- sub(".* ", "", rownames(m)) == "TRUE"
  job <- as.integer(sub(" .*", "", rownames(m)))
  take <- function(k) {
    out <- matrix(0, length(jobs), ncol(m), dimnames = list(NULL, colnames(m)))
    out[match(job[side == k], jobs), ] <- m[side == k, ]
    out
  }
  list(lo = take(FALSE), hi = take(TRUE))
}, mc.cores = cores)
set.seed(1)
boot <- replicate(n_boot, sample(length(jobs), replace = TRUE))
value_of <- function(ids, i) {                 # mean over cells, each with the same weight
  v <- rowMeans(vapply(ids, function(k) {
    split_m(colSums(counts[[k]]$lo[i, , drop = FALSE]), colSums(counts[[k]]$hi[i, , drop = FALSE]))
  }, numeric(11)))
  # share of the change of M owed to each gate, and of the change of blocking owed to packing
  c(v, v[c("absent", "blocked", "founders")] / v[["change"]],
    v[["packing"]] / sum(v[terms])) |>
    stats::setNames(c(names(v), paste0("share_", c("absent", "blocked", "founders", "packing"))))
}
with_ci <- function(ids) {
  b <- do.call(cbind, parallel::mclapply(seq_len(n_boot), function(r) value_of(ids, boot[, r]),
                                         mc.cores = cores))
  cbind(value = value_of(ids, seq_along(jobs)), low = apply(b, 1, function(v) ci(v)[1]),
        high = apply(b, 1, function(v) ci(v)[2]))
}
tab <- cbind(cells, t(vapply(seq_len(nrow(cells)), value_of, numeric(15), i = seq_along(jobs))))
print(cbind(tab[1:5], round(tab[7:17], 3)), row.names = FALSE)

# Where M falls and where it rises with immigrants, and the case between them, per network ----
evo <- cells$h2 > 0
corners <- list()
for (k in unique(cells$network)) {
  corners[[paste(k, "falls")]] <- which(evo & cells$network == k & cells$pool == 10 &
                                          cells$inter == 1)
  corners[[paste(k, "middle")]] <- which(evo & cells$network == k & cells$pool == 100 &
                                           cells$inter == 1)
  corners[[paste(k, "rises")]] <- which(evo & cells$network == k & cells$pool == 100 &
                                          cells$inter < 1)
}
corners <- lapply(corners, with_ci)
for (k in names(corners)) {
  cat("\n", k, "\n")
  print(round(corners[[k]], 4))
}

# Islands ----
e <- read_part("islands")
cat("\n", length(unique(e$job)), "jobs of islands;", sum(e$size == 0), "empty of", nrow(e), "\n")
e <- e[e$size > 0, ]
e$absent <- e$share_b < share_rare
e$blocked <- e$igr < igr_min
e$log_load <- log(e$load - 1)
e$log_packing <- log(e$packing)
shape <- c("species", "immigrants", "inter", "arrival", "h2")
islands <- stats::aggregate(e[c("s_eff", "r_bar", "packing", "subsidy", "load", "absent",
                                "blocked")], e[shape], mean)
# contrasts between two levels, mean over the other treatments, per job
contrast <- function(v, keep, factor, levels) {
  z <- e[keep, ]
  w <- tapply(as.numeric(z[[v]]), list(z$job, z[[factor]]), mean)[, as.character(levels)]
  x <- w[, 2] - w[, 1]
  c(value = mean(x), low = mean(x) - 1.96 * stats::sd(x) / sqrt(length(x)),
    high = mean(x) + 1.96 * stats::sd(x) / sqrt(length(x)))
}
strong <- e$immigrants == 25.6
ev <- e$h2 > 0
tests <- rbind(
  "species 1 to 16, log load, inter 1" =
    contrast("log_load", ev & !e$arrival & strong & e$inter == 1, "species", c(1, 16)),
  "species 1 to 16, log load, inter 0.8" =
    contrast("log_load", ev & !e$arrival & strong & e$inter == 0.8, "species", c(1, 16)),
  "species 1 to 16, log packing, inter 0.8, few immigrants" =
    contrast("log_packing", ev & !e$arrival & e$immigrants == 0.4 & e$inter == 0.8, "species",
             c(1, 16)),
  "species 1 to 16, log load, inter 1, no evolution" =
    contrast("log_load", !ev & !e$arrival & strong & e$inter == 1, "species", c(1, 16)),
  "immigrants 0.1 to 25.6, absent, inter 1, 16 species, arrival" =
    contrast("absent", ev & e$arrival & e$inter == 1 & e$species == 16, "immigrants", c(0.1, 25.6)),
  "species 1 to 16, absent, inter 1, 0.1 immigrants, arrival" =
    contrast("absent", ev & e$arrival & e$inter == 1 & e$immigrants == 0.1, "species", c(1, 16)),
  "inter 1 to 0.8, absent, 0.1 immigrants, 16 species, arrival" =
    contrast("absent", ev & e$arrival & e$species == 16 & e$immigrants == 0.1, "inter", c(1, 0.8)))
cat("\nContrasts in the islands\n")
print(round(tests, 3))
if (!pilot) {
  saveRDS(list(jobs = length(jobs), cells = tab, corners = corners, islands = islands,
               tests = tests), "data-raw/monopolization_mechanism.rds")
}

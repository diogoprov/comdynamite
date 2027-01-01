# Genetic dilution: what changes when the assumptions of the theory are relaxed.
# Criteria: dev/criterios-diluicao-extensoes.md. Theory: dev/teoria-diluicao-genetica.qmd.
# All data are simulated.
#
#   Rscript data-raw/genetic_dilution_extensions.R PART      PILOT=1 for its own seeds
#
# PART is one of
#   trait        competition that falls with the difference of traits, population engine
#   individuals  the same from individuals, where genetic variance is not fixed
#   coexistence  competition between species below 1: how many species stay adapted
#   drift        ecological drift around the threshold of dominance, two species
#   mutation     genetic variance lost by drift and renewed by mutation, engine of the package
#   routes       exploratory: which effect of trait-dependent competition changes the sign
#   start        exploratory: immigrants per species fixed, from a dominant already adapted
#   sign_population, sign_individuals   the change of sign, with the same start in both engines
# Each writes dilution_ext_PART.rds in JOBS. genetic_dilution_extensions_analysis.R joins them.

# Settings ----
part <- commandArgs(TRUE)[1]
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "4"))
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("extensions", if (pilot) "_pilot" else ""))
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)
seed0 <- 15e6 + if (pilot) 5e5 else 0
seed_sign <- 17e6 + if (pilot) 5e5 else 0
alpha_intra <- 0.01
d <- 0.1                       # emigration
r_max <- 5
sigma2 <- 100
var_g <- 6
var_e <- 14
var_p <- var_g + var_e
width <- sigma2 + var_p
s <- var_g / width
growth <- (1 - d) * r_max * sqrt(sigma2 / width)
flow_low <- 6.4 / (1 - d)      # immigrants per step, as in genetic_dilution.R
flow_high <- 25.6 / (1 - d)

# One step of many islands (rows) with several species (columns) ----
# The lag x is 0 when adapted to the island and 1 as in the sources, at distance `dist`.
# Competition between species is inter * exp(-difference^2 / (2 w^2)), with w = Inf for none.
# It also selects: the mean moves away from those of the competitors, by G times the gradient of
# the log of mean fitness. Sources are implicit: `flow` immigrants with lag 1. `w_select` gives
# selection a width of its own, to separate the two effects (part routes), and `g` is the genetic
# variance
island_step <- function(n, x, flow, dist, w, inter, drift, w_select = w, g = var_g) {
  width <- sigma2 + g + var_e
  growth <- (1 - d) * r_max * sqrt(sigma2 / width)
  k <- ncol(n)
  crowd <- gradient <- matrix(0, nrow(n), k)
  for (j in seq_len(k)) {
    gap <- (x - x[, j]) * dist
    a <- inter * exp(-gap^2 / (2 * w^2))
    a[, j] <- 1
    crowd <- crowd + alpha_intra * n[, j] * a
    b <- inter * exp(-gap^2 / (2 * w_select^2))
    b[, j] <- 1
    gradient <- gradient + alpha_intra * n[, j] * b * gap / w_select^2
  }
  away <- g * gradient / (1 + crowd) / dist      # a matrix: one value per species
  away[dist == 0, ] <- 0
  y <- (1 - g / width) * x + away
  stay <- n * growth * exp(-(x * dist)^2 / (2 * width)) / (1 + crowd)
  arrive <- flow
  if (drift) {
    born <- stats::rpois(length(stay), stay / (1 - d))
    stay[] <- stats::rbinom(length(stay), born, 1 - d)
    noise <- stats::rnorm(length(stay), 0, sqrt(g / pmax(born, 1)))
    y <- y + ifelse(dist > 0 & born > 0, noise / dist, 0)
    arrive[] <- stats::rpois(length(stay), flow)
  }
  n_new <- stay + arrive
  x_new <- (stay * y + arrive) / n_new
  x_new[n_new == 0] <- 1
  list(n = n_new, x = x_new)
}
# runs the islands of `plan` (columns dist, w, inter, flow per species) with `k` species from
# the abundances `start`; returns the share and lag of the most abundant species, averaged over
# the second half, and the number of species with a mean lag below 0.5
run_islands <- function(plan, k, start, n_steps, drift, x0 = 1, g = var_g) {
  m <- nrow(plan)
  n <- matrix(start, m, k, byrow = TRUE)
  x <- matrix(x0, m, k, byrow = TRUE)
  flow <- matrix(plan$flow, m, k)
  share <- lag <- total <- 0
  x_mean <- matrix(0, m, k)
  kept <- 0
  for (t in seq_len(n_steps)) {
    new <- island_step(n, x, flow, plan$dist, plan$w, plan$inter, drift, g = g)
    n <- new$n
    x <- new$x
    if (t > n_steps / 2 && t %% 20 == 0) {
      top <- cbind(seq_len(m), max.col(n, ties.method = "first"))
      share <- share + n[top] / rowSums(n)
      lag <- lag + x[top]
      x_mean <- x_mean + x
      kept <- kept + 1
    }
  }
  data.frame(plan, species = k, share = share / kept, lag = lag / kept,
             adapted = rowSums(x_mean / kept < 0.5))
}
one_first <- function(k) c(10, rep(0, k - 1))
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"),
                           part, ..., "\n")
save_part <- function(x) saveRDS(x, file.path(jobs_dir, paste0("dilution_ext_", part, ".rds")))

# Trait-dependent competition ----
widths <- c(Inf, 20, 14, 11, 9)
part_trait <- function(reps) {
  # the even split is the equilibrium of one species; it is unstable when
  # D^2 x (1 - x) / V > m + (1 - m) G (1 / V - (L - 1) / (L w^2))
  excess <- function(dist, w) {
    one <- run_islands(data.frame(dist = dist, w = Inf, inter = 1, flow = flow_low), 1, 200, 4000,
                       FALSE)
    m <- one$lag * s / (1 - one$lag + s * one$lag)
    load <- alpha_intra * flow_low / m
    dist^2 * one$lag * (1 - one$lag) / width -
      (m + (1 - m) * var_g * (1 / width - load / (1 + load) / w^2))
  }
  critical <- vapply(widths, function(w) stats::uniroot(excess, c(0.5, 12), w = w)$root, 0)
  cells <- expand.grid(w = widths, dist = c(1:8, 10, 15))
  cells$inter <- 1
  cells$flow <- flow_low / 2
  threshold <- run_islands(cbind(rep = rep(seq_len(reps), each = nrow(cells)), cells[
    rep(seq_len(nrow(cells)), reps), ]), 2, c(140, 137), 2000, TRUE, 0.3)
  predicted <- run_islands(cells, 2, c(140, 137), 20000, FALSE, 0.3)
  supply <- expand.grid(set = c("total", "each"), k = c(1, 2, 4, 8, 16), w = c(Inf, 20, 10))
  supply <- do.call(rbind, lapply(seq_len(nrow(supply)), function(i) {
    z <- supply[i, ]
    plan <- data.frame(rep = seq_len(reps), set = z$set, dist = 15, w = z$w, inter = 1,
                       flow = if (z$set == "total") flow_high / z$k else flow_low)
    sim <- run_islands(plan, z$k, one_first(z$k), 1000, TRUE)
    sim$theory_lag <- run_islands(plan[1, ], z$k, one_first(z$k), 1000, FALSE)$lag
    sim
  }))
  list(critical = data.frame(w = widths, dist = critical), threshold = threshold,
       predicted = predicted, supply = supply)
}

# The same from individuals ----
# Sexual, infinitesimal model: offspring are the midparent plus N(0, G / 2). Fecundity falls with
# the distance to the optimum and with the competition felt by the phenotype of each individual.
# The kernel between phenotypes has width sqrt(w^2 - 2 P), and its height is set so that a
# population with phenotypic variance P competes with itself as in the population engine
run_individuals <- function(seed, k, flow, w, dist = 15, n_steps = 400, n0 = 300, x0 = 0) {
  set.seed(seed)
  kernel2 <- w^2 - 2 * var_p
  height <- if (is.finite(w)) sqrt((kernel2 + 2 * var_p) / kernel2) else 1
  sp <- rep(1L, n0)
  a <- stats::rnorm(n0, x0 * dist, sqrt(var_g))
  out <- NULL
  for (t in seq_len(n_steps)) {
    z <- a + stats::rnorm(length(a), 0, sqrt(var_e))
    crowd <- if (is.finite(w)) {
      alpha_intra * height * colSums(exp(-outer(z, z, "-")^2 / (2 * kernel2)))
    } else alpha_intra * length(z)
    fecundity <- r_max * exp(-z^2 / (2 * sigma2)) / (1 + crowd)
    mother <- rep(seq_along(z), stats::rpois(length(z), (1 - d) * fecundity))
    father <- mother
    for (i in unique(sp[mother])) {
      pool <- which(sp == i)
      of_i <- which(sp[mother] == i)
      father[of_i] <- pool[sample.int(length(pool), length(of_i), TRUE, fecundity[pool])]
    }
    arrive <- stats::rpois(k, flow)
    sp <- c(sp[mother], rep(seq_len(k), arrive))
    a <- c((a[mother] + a[father]) / 2 + stats::rnorm(length(mother), 0, sqrt(var_g / 2)),
           stats::rnorm(sum(arrive), dist, sqrt(var_g)))
    if (t > n_steps / 2 && t %% 10 == 0) {
      size <- tabulate(sp, k)
      top <- which.max(size)
      out <- rbind(out, c(share = size[top] / sum(size), lag = mean(a[sp == top]) / dist,
                          g = stats::var(a[sp == top])))
    }
  }
  colMeans(out)
}
part_individuals <- function(reps) {
  plan <- expand.grid(rep = seq_len(reps), species = c(1, 2, 4, 8, 16), w = c(Inf, 20, 10),
                      set = c("total", "each"), stringsAsFactors = FALSE)
  plan$flow <- ifelse(plan$set == "total", flow_high / plan$species, flow_low)
  cbind(plan, do.call(rbind, parallel::mclapply(seq_len(nrow(plan)), function(i) {
    with(plan[i, ], run_individuals(seed0 + i, species, flow, w))
  }, mc.cores = cores, mc.preschedule = FALSE)))
}

# How many species stay adapted with competition below 1 ----
part_coexistence <- function(reps) {
  plan <- expand.grid(species = c(4, 8, 16), inter = c(0.5, 0.8), total = c(flow_low, flow_high))
  do.call(rbind, parallel::mclapply(seq_len(nrow(plan)), function(i) {
    set.seed(seed0 + i)
    z <- plan[i, ]
    k <- z$species
    cell <- data.frame(dist = 15, w = Inf, inter = z$inter, flow = z$total / k)
    # a number of adapted species is stable if it is still there after a small perturbation
    states <- do.call(rbind, lapply(0:k, function(j) {
      start <- c(rep(250 / max(j, 1), j), rep(0, k - j)) * (1 + 1e-3 * seq_len(k))
      cbind(j = j, run_islands(cell, k, start, 4000, FALSE, c(rep(0.1, j), rep(1, k - j))))
    }))
    states <- states[states$adapted == states$j, ]
    sim <- run_islands(cbind(rep = seq_len(reps), cell[rep(1, reps), ]), k, rep(0, k), 2000, TRUE)
    sim$total <- z$total
    sim$stable <- sim$adapted %in% states$j
    sim$n_stable <- nrow(states)
    sim$theory_lag <- states$lag[match(sim$adapted, states$j)]
    sim$one_dominant_lag <- run_islands(cell, k, one_first(k), 1000, FALSE)$lag
    sim
  }, mc.cores = cores))
}

# Exploratory, written after the criteria: why the sign changes with competition by trait ----
# Deterministic, D = 15, immigrants per species fixed. The width acts on density, selection or both
part_routes <- function(reps) {
  plan <- expand.grid(route = c("nada", "densidade", "seleção", "densidade e seleção"),
                      species = c(1, 8), stringsAsFactors = FALSE)
  cbind(plan, t(mapply(function(route, k) {
    w <- if (route %in% c("densidade", "densidade e seleção")) 10 else Inf
    w_select <- if (route %in% c("seleção", "densidade e seleção")) 10 else Inf
    n <- matrix(c(250, rep(0, k - 1)), 1)
    x <- matrix(c(0.1, rep(1, k - 1)), 1)
    for (t in 1:4000) {
      new <- island_step(n, x, matrix(flow_low, 1, k), 15, w, 1, FALSE, w_select)
      n <- new$n
      x <- new$x
    }
    c(lag = x[1], n = n[1])
  }, plan$route, plan$species)))
}

# Exploratory, after E3 failed: the population engine from a dominant that is already adapted, as in
# the engine of individuals, and not from ten maladapted individuals
part_start <- function(reps) {
  cells <- expand.grid(k = c(1, 8, 16), w = c(Inf, 20, 10))
  do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    k <- cells$k[i]
    plan <- data.frame(rep = seq_len(reps), dist = 15, w = cells$w[i], inter = 1, flow = flow_low)
    run_islands(plan, k, c(300, rep(0, k - 1)), 1000, TRUE, c(0, rep(1, k - 1)))
  }))
}

# The change of sign, with the same start in both engines ----
# Criteria: dev/criterios-diluicao-inversao.md. Immigrants per species fixed, D = 15. The first
# species starts with 300 adapted individuals or with 10 as in the sources
part_sign_population <- function(reps) {
  set.seed(seed_sign)
  starts <- c("adapted", "source")
  cells <- rbind(expand.grid(start = starts, k = c(1, 8, 16), w = c(Inf, 10), g = 6),
                 expand.grid(start = starts, k = c(1, 8, 16), w = 10, g = 14))
  do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    z <- cells[i, ]
    plan <- data.frame(rep = seq_len(reps), start = z$start, g = z$g, dist = 15, w = z$w, inter = 1,
                       flow = flow_low)
    adapted <- z$start == "adapted"
    run_islands(plan, z$k, c(if (adapted) 300 else 10, rep(0, z$k - 1)), 1000, TRUE,
                c(if (adapted) 0 else 1, rep(1, z$k - 1)), z$g)
  }))
}
part_sign_individuals <- function(reps) {
  plan <- expand.grid(rep = seq_len(reps), start = c("adapted", "source"), species = c(1, 8, 16),
                      w = c(Inf, 10), stringsAsFactors = FALSE)
  cbind(plan, do.call(rbind, parallel::mclapply(seq_len(nrow(plan)), function(i) {
    adapted <- plan$start[i] == "adapted"
    run_individuals(seed_sign + i, plan$species[i], flow_low, plan$w[i],
                    n0 = if (adapted) 300 else 10, x0 = if (adapted) 0 else 1)
  }, mc.cores = cores, mc.preschedule = FALSE)))
}

# Ecological drift, two species: the share of one follows a Markov chain ----
# Given its share p, each lag is at the equilibrium of its immigrants over its residents; the
# next share is a binomial draw among all the individuals of the island
chain <- function(dist, flow) {
  lag_of <- function(m) m / (m + s * (1 - m))
  size <- 310
  for (i in 1:30) {
    p <- (0:size) / size
    stay <- function(q) {
      n <- pmax(q * size, 0.5)
      n * growth * exp(-(dist * lag_of(pmin(flow / 2 / n, 1)))^2 / (2 * width))
    }
    total <- rep(size, size + 1)
    for (j in 1:60) total <- (stay(p) + stay(1 - p)) / (1 + alpha_intra * total) + flow
    next_p <- (stay(p) / (1 + alpha_intra * total) + flow / 2) / total
    step <- t(vapply(next_p, function(q) stats::dbinom(0:size, size, q), numeric(size + 1)))
    for (j in 1:14) step <- step %*% step
    stationary <- step[1, ] / sum(step[1, ])
    size_new <- round(sum(stationary * total))
    if (size_new == size) break
    size <- size_new
  }
  top <- pmax(p, 1 - p)
  c(theory_share = sum(stationary * top),
    theory_lag = sum(stationary * lag_of(pmin(flow / 2 / (top * size), 1))))
}
part_drift <- function(reps) {
  cells <- data.frame(dist = c(0, 3, 4.5, 6, 7, 8, 10, 15), w = Inf, inter = 1, flow = flow_low / 2)
  plan <- cbind(rep = rep(seq_len(reps), each = nrow(cells)),
                cells[rep(seq_len(nrow(cells)), reps), ])
  sim <- run_islands(plan, 2, c(150, 150), 6000, TRUE, 0.3)
  theory <- t(vapply(cells$dist, chain, numeric(2), flow = flow_low))
  cbind(sim, theory[match(sim$dist, cells$dist), ])
}

# Genetic variance lost by drift and renewed by mutation ----
part_mutation <- function(reps) {
  suppressMessages(devtools::load_all(".", quiet = TRUE))
  n_source <- (growth - 1) / alpha_intra
  mutation <- var_g * (1 - d) / (2 * n_source)   # keeps the variance of the sources at var_g
  plan <- expand.grid(island = 1:4, species = c(1, 2, 4, 8, 16), dist = c(3, 15))
  n_i <- nrow(plan)
  isl <- rep(seq_len(n_i), plan$species)
  sp <- sequence(plan$species)
  n <- n_i + length(isl) + 1L                    # the last one is an empty sink
  from <- n_i + seq_along(isl)
  w <- flow_low / plan$species[isl] * (1 - d) / (n_source * d)
  kernel <- matrix(0, n, n)
  kernel[cbind(from, isl)] <- w
  kernel[cbind(from, n)] <- 1 - w
  kernel[seq_len(n_i), n] <- 1
  kernel[n, 1] <- 1
  land <- landscape_matrix(kernel, c(50 - plan$dist, rep(50, length(isl)), 1000))
  name <- paste0("s", 1:16)
  traits <- data.frame(optimum = rep(50, 16), sigma = sqrt(sigma2), r_max = r_max, row.names = name)
  initial <- matrix(0L, n, 16, dimnames = list(NULL, name))
  initial[cbind(from, sp)] <- as.integer(n_source)
  alpha <- matrix(alpha_intra, 16, 16, dimnames = list(name, name))
  one <- function(i, dynamic) {
    set.seed(seed0 + i)
    sim <- simulate_metacommunity(
      land, traits, alpha, dispersal = d, n_steps = 1000, seed_steps = numeric(0), seed_mean = 0,
      initial = initial, immigration = "multinomial", record_steps = seq(600, 1000, by = 50),
      evolution = evolution_control(genetic_var = var_g, env_var = var_e,
                                    mutation_var = if (dynamic) mutation))
    size <- sim$history[seq_len(n_i), , ]
    lag <- sweep(sim$evolution$history[seq_len(n_i), , ] - 50, 1, plan$dist, "/") + 1
    at <- apply(size, 3, max.col, ties.method = "first")
    steps <- seq_len(dim(size)[3])
    data.frame(rep = i, dynamic = dynamic, plan,
               mean_lag = rowMeans(vapply(steps, function(t) {
                 rowSums(size[, , t] * lag[, , t], na.rm = TRUE) / rowSums(size[, , t])
               }, numeric(n_i))),
               lag = rowMeans(vapply(steps, function(t) lag[, , t][cbind(seq_len(n_i), at[, t])],
                                     numeric(n_i))))
  }
  jobs <- expand.grid(i = seq_len(reps), dynamic = c(FALSE, TRUE))
  do.call(rbind, parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    one(jobs$i[j], jobs$dynamic[j])
  }, mc.cores = cores, mc.preschedule = FALSE))
}

# Run ----
reps <- c(trait = 224, individuals = 64, coexistence = 224, drift = 224, mutation = 32,
          routes = 1, start = 224, sign_population = 1000, sign_individuals = 64)
stopifnot(part %in% names(reps))
n_rep <- if (pilot) max(4, reps[[part]] %/% 8) else reps[[part]]
set.seed(seed0 + match(part, names(reps)) * 1000)
stamp("start", n_rep, "replicates")
save_part(switch(part, trait = part_trait(n_rep), individuals = part_individuals(n_rep),
                 coexistence = part_coexistence(n_rep), drift = part_drift(n_rep),
                 mutation = part_mutation(n_rep), routes = part_routes(n_rep),
                 start = part_start(n_rep),
                 sign_population = part_sign_population(n_rep),
                 sign_individuals = part_sign_individuals(n_rep)))
stamp("end")

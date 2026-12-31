# Package A, monopolization in space and time: shared functions of the four studies
# (questions 16, 13, 30 and 7). Design, hypotheses and criteria: dev/plano-pacote-monopolizacao.md.
#
# Sourced by mono_run.R, mono_validity.R and mono_analysis.R. All data are simulated.
#
# INDEX, per site. The environment and the residents are followed over the last `n_window` steps,
# and rates are means of logs over them, so that fluctuating environments are covered.
#   b     the species with the best mean log growth at the site with its ORIGINAL optimum
#   igr   mean log growth of b when rare, with its original optimum, among the residents as they
#         are: log((1 - g) s + g (1 - d) r_b / (1 + alpha g T)), with T = active + dormant
#         individuals and d the share that emigrates and, being rare, does not come back
#   igr0  the same if the residents kept their original optima: the density that the best resident
#         would sustain, for which its own growth is 1, replaces the observed one
#   monopolized = share of b < 1%, igr < 0.005 and igr0 > 0.005
#   open        = share of b < 1% and igr >= 0.005: b could enter but has not arrived
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)

# Settings ----
n_sp <- 10L
alpha_intra <- 0.01
r_max <- 5
var_p <- 20            # phenotypic variance, G + V_E, the same with and without evolution
n_found <- 10L         # founders of the single species of each site
n_window <- 100L
igr_min <- 0.005
share_rare <- 0.01
steps_default <- 1000L

# Growth of a population with mean phenotype z in environment e (as in evolution_control()) ----
fit_gauss <- function(e, z, sigma) {
  s2 <- sigma^2
  r_max * sqrt(s2 / (s2 + var_p)) * exp(-(e - z)^2 / (2 * (s2 + var_p)))
}

# Community: network, environment, optima and founders, the same for all the cells ----
make_community <- function(seed, n = 50L, env_range = c(0, 100), branching = 0.3) {
  set.seed(seed)
  net <- river_network(n, branching = branching)
  optimum <- (seq_len(n_sp) - stats::runif(n_sp)) / n_sp * 100
  list(seed = seed, n = n, net = net, optimum = optimum,
       env = stats::runif(n, env_range[1], env_range[2]),
       founder = sample(n_sp, n, replace = TRUE))
}

# Landscapes. "long": the same values of the environment, sorted along the river ----
make_landscape <- function(com, type = "river") {
  env <- com$env
  if (type == "long") env <- sort(env)[rank(com$net$distance, ties.method = "first")]
  river <- function(...) landscape_river(com$net, env = env, ...)
  land <- switch(type,
    river = , long = river(scale_down = 2, scale_up = 2),
    drift = river(scale_down = 4, scale_up = 0.5),
    overland = river(scale_down = 2, scale_up = 2, overland = 0.2, overland_scale = 1),
    implicit = landscape_implicit(com$n),
    stop("unknown landscape: ", type))
  land$env <- env
  land
}

# Environment through time (sites x steps), or NULL if constant ----
make_env_time <- function(env, scenario, n_steps, seed) {
  half <- n_steps %/% 2
  ramp <- function(total) c(rep(0, n_steps - half), seq(0, total, length.out = half))
  path <- switch(scenario,
    constant = return(NULL),
    slow = ramp(10),
    fast = ramp(20),
    fluctuating = {
      set.seed(seed)
      sd_total <- 5
      rho <- 0.9
      as.numeric(stats::filter(stats::rnorm(n_steps, 0, sd_total * sqrt(1 - rho^2)), rho,
                               method = "recursive",
                               init = stats::rnorm(1, 0, sd_total)))
    },
    stop("unknown scenario: ", scenario))
  outer(env, path, "+")
}

# Patch extinctions as a sites x steps matrix of 0 and 1, so that their dates are known.
# "clustered": the network is cut in groups of close sites, and a group is lost as a whole; the
# frequency per site is the same as with independent extinctions ----
make_disturbance <- function(com, rate, layout, n_steps, seed) {
  if (rate == 0) return(NULL)
  set.seed(seed)
  if (layout == "independent") {
    return(matrix(stats::rbinom(com$n * n_steps, 1, rate), com$n))
  }
  d <- landscape_river(com$net, env = com$env)$dist
  group <- stats::cutree(stats::hclust(stats::as.dist(d), "average"), k = com$n %/% 5)
  matrix(stats::rbinom(max(group) * n_steps, 1, rate), max(group))[group, , drop = FALSE]
}

# One simulation ----
run_mono <- function(com, land, h2, dispersal, seed, n_steps = steps_default, sigma = 10,
                     inter = 1, env_time = NULL, disturbance = NULL, germination = 1,
                     survival = 1, steps_per_generation = 1, plasticity = 0) {
  sp <- paste0("s", seq_len(n_sp))
  traits <- data.frame(optimum = com$optimum, sigma = sigma, r_max = r_max, row.names = sp)
  alpha <- matrix(alpha_intra * inter, n_sp, n_sp, dimnames = list(sp, sp))
  diag(alpha) <- alpha_intra
  initial <- matrix(0L, com$n, n_sp, dimnames = list(NULL, sp))
  initial[cbind(seq_len(com$n), com$founder)] <- n_found
  dormancy <- if (germination < 1) dormancy_control(germination, survival)
  set.seed(seed)
  simulate_metacommunity(
    land, traits, alpha, dispersal = dispersal, n_steps = n_steps, env_time = env_time,
    seed_steps = numeric(0), seed_mean = 0, initial = initial, immigration = "multinomial",
    disturbance = if (is.null(disturbance)) 0 else disturbance, dormancy = dormancy,
    record_steps = seq(n_steps - n_window, n_steps),
    evolution = evolution_control(genetic_var = h2 * var_p, env_var = (1 - h2) * var_p,
                                  steps_per_generation = steps_per_generation,
                                  plasticity = plasticity))
}

# The index of each site, from a run of run_mono() ----
site_index <- function(sim, dispersal, env_time = NULL, sigma = 10, inter = 1, germination = 1,
                       survival = 1, plasticity = 0, rare = share_rare) {
  n <- nrow(sim$abundance)
  n_steps <- sim$n_steps
  opt <- sim$traits$optimum
  env <- as.numeric(sim$landscape$env)
  steps <- seq(n_steps - n_window + 1, n_steps)
  e <- if (is.null(env_time)) matrix(env, n, n_window) else env_time[, steps, drop = FALSE]
  e0 <- mean(if (is.null(env_time)) env else env_time[, 1])
  total <- sim$history
  if (!is.null(sim$bank_history)) total <- total + sim$bank_history
  # the density met at step t is that recorded at the end of step t - 1
  before <- total[, , seq_len(n_window), drop = FALSE]
  g <- germination
  s <- survival
  grow <- function(r, load) log((1 - g) * s + g * (1 - dispersal) * r / load)
  # fitness of each species with its original optimum (and its plastic response), over the window
  r0 <- vapply(seq_len(n_sp), function(k) {
    fit_gauss(e, opt[k] + plasticity * (e - e0), sigma)
  }, e)                                                          # sites x window x species
  b <- max.col(apply(log(r0), c(1, 3), mean), ties.method = "first")
  rb <- t(vapply(seq_len(n), function(i) r0[i, , b[i]], numeric(n_window)))
  # residents as they are; competition of b with others has the weight `inter`
  load <- 1 + alpha_intra * inter * g * apply(before, c(1, 3), sum)
  igr <- rowMeans(grow(rb, load))
  # residents with their original optima: the best one present sustains growth 1
  now <- total[, , n_window + 1]
  present <- now >= 1
  present[cbind(seq_len(n), b)] <- FALSE
  need <- (1 - (1 - g) * s) / g
  best <- vapply(seq_len(n), function(i) {
    if (!any(present[i, ])) return(NA_integer_)
    k <- which(present[i, ])
    k[which.max(colMeans(log(r0[i, , k, drop = FALSE][1, , , drop = TRUE] |>
                               matrix(nrow = n_window))))]
  }, 1L)
  rr <- t(vapply(seq_len(n), function(i) {
    if (is.na(best[i])) rep(NA_real_, n_window) else r0[i, , best[i]]
  }, numeric(n_window)))
  # with competition between species stronger than within, the load on b is higher
  load0 <- 1 + inter * pmax(rr / need - 1, 0)
  igr0 <- rowMeans(grow(rb, load0))
  size <- rowSums(now)
  share_b <- ifelse(size > 0, now[cbind(seq_len(n), b)] / size, NA)
  absent <- !is.na(share_b) & share_b < rare &
    rowMeans(grow(rb, 1)) > igr_min
  z <- sim$evolution$genetic + plasticity * (e[, n_window] - e0)
  active <- sim$abundance
  lag <- rowSums(active * abs(z - e[, n_window]), na.rm = TRUE) / rowSums(active)
  data.frame(site = seq_len(n), best = b, dominant = max.col(now, ties.method = "first"),
             size = size, share_b = share_b, igr = igr, igr0 = igr0,
             monopolized = absent & igr < igr_min & !is.na(igr0) & igr0 > igr_min,
             open = absent & igr >= igr_min,
             sorted = !is.na(share_b) & share_b >= 0.5,
             richness = rowSums(now >= 1), gamma = sum(colSums(now) >= 1), lag = lag)
}

# Expected number of immigrants of each site per step, from the last abundances ----
expected_immigrants <- function(sim, land, dispersal) {
  size <- rowSums(sim$abundance)
  if (is.null(land$dispersal)) {                                 # spatially implicit
    return((sum(size) - size) * dispersal / (length(size) - 1))
  }
  as.numeric(crossprod(land$dispersal, size * dispersal))
}

# Atomic write, so that an interrupted run leaves no half file ----
save_job <- function(x, file) {
  tmp <- paste0(file, ".tmp", Sys.getpid())
  saveRDS(x, tmp)
  invisible(file.rename(tmp, file))
}

stamp <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), ..., "\n")
}

# Genetic dilution: the theory behind genetic_dilution.R, checked without fitted parameters.
# Derivation and reading of the results: dev/teoria-diluicao-genetica.qmd. All data are simulated.
# EXPLORATORY: the checks were not preceded by committed criteria.
#
#   Rscript data-raw/genetic_dilution_theory.R          about one minute with 16 cores
#
# Writes data-raw/genetic_dilution_theory.rds, with
#   curve, islands   constant G: theory against the summaries of genetic_dilution.rds
#   threshold        constant G: dominance among identical species against the distance D
#   dynamic          G that follows from individuals: simulate_individuals() against two theories
source("data-raw/mono_engine.R")

# Settings ----
cores <- as.integer(Sys.getenv("CORES", "16"))
d <- 0.1                       # emigration, of islands and sources
sigma <- 10
var_g <- 6
var_e <- 14
width <- sigma^2 + var_g + var_e
s <- var_g / width             # share of the lag that selection removes per step
growth <- (1 - d) * r_max * sqrt(sigma^2 / width)   # growth of an adapted population
n_source <- (growth - 1) / alpha_intra              # residents of a source
# genetic_dilution.R set the emigrants from the residents after dispersal, but they leave before
# it, when a source is 1 / (1 - d) larger: the real flow is the nominal one over 1 - d
real_flow <- function(nominal) nominal / (1 - d)

# Constant G: the recursion of means and abundances on one island (source at lag 1) ----
recursion <- function(flow, inter, dist, start, n_steps) {
  n <- start
  x <- rep(1, length(flow))
  for (i in seq_len(n_steps)) {
    crowd <- 1 + alpha_intra * ((1 - inter) * n + inter * sum(n))
    stay <- n * growth * exp(-(dist * x)^2 / (2 * width)) / crowd
    y <- (1 - s) * x
    n <- stay + flow
    x <- (stay * y + flow) / n
  }
  i <- which.max(n)
  c(size = n[i], share = n[i] / sum(n), lag = x[i])
}
lag_of <- function(m) m / (m + s * (1 - m))

old <- readRDS("data-raw/genetic_dilution.rds")
curve <- data.frame(flow = real_flow(old$reference$focal), lag = old$reference$lag)
curve$theory <- vapply(curve$flow, function(f) recursion(f, 1, 15, 1, 1000)["lag"], 0)
islands <- old$means[old$means$set %in% c("total", "each") & old$means$dominant, ]
islands <- islands[c("set", "species", "focal", "inter", "size", "lag")]
islands$flow <- real_flow(islands$focal)
islands <- cbind(islands, t(mapply(function(f, k, a) {
  one <- recursion(rep(f, k), a, 15, c(1, rep(0, k - 1)), 1000)   # one species first
  even <- recursion(rep(f, k), a, 15, rep(0, k), 5000)            # all alike
  c(theory_size = one[["size"]], theory_lag = one[["lag"]], even_lag = even[["lag"]])
}, islands$flow, islands$species, islands$inter)))

# Islands and their sources, one per species, as a landscape ----
# `island` and `sp` of each source, `w` the share of its emigrants that go to the island
island_landscape <- function(island, sp, w, env_island) {
  n_i <- length(env_island)
  n <- n_i + length(island) + 1L                           # the last one is an empty sink
  from <- n_i + seq_along(island)
  stopifnot(w <= 1)
  kernel <- matrix(0, n, n)
  kernel[cbind(from, island)] <- w
  kernel[cbind(from, n)] <- 1 - w
  kernel[seq_len(n_i), n] <- 1
  kernel[n, 1] <- 1
  k <- max(sp)
  initial <- matrix(0L, n, k, dimnames = list(NULL, paste0("s", seq_len(k))))
  list(land = landscape_matrix(kernel, c(env_island, rep(50, length(island)), 1000)),
       initial = initial, sources = cbind(from, sp),
       traits = data.frame(optimum = rep(50, k), sigma = sigma, r_max = r_max,
                           row.names = colnames(initial)))
}
# the most abundant species of each island at each recorded step
dominants <- function(sim, plan) {
  i <- seq_len(nrow(plan))
  z <- sim$evolution$history
  v <- sim$evolution$variance_history
  do.call(rbind, lapply(seq_len(dim(sim$history)[3]), function(t) {
    h <- sim$history[i, , t]
    at <- cbind(i, max.col(h))
    data.frame(plan, share = h[at] / rowSums(h), lag = (z[i, , t][at] - 50 + plan$dist) / plan$dist,
               g = if (is.null(v)) NA else v[i, , t][at])
  }))
}
summarise_runs <- function(runs, by) {
  runs$lag[!is.finite(runs$lag)] <- NA                     # D = 0 has no lag
  per_run <- stats::aggregate(runs[c("share", "lag", "g")], runs[c(by, "run")], mean)
  out <- stats::aggregate(per_run[c("share", "lag", "g")], per_run[by], mean)
  se <- stats::aggregate(per_run[c("share", "lag")], per_run[by],
                         function(v) stats::sd(v) / sqrt(length(v)))
  cbind(out, se_share = se$share, se_lag = se$lag)
}

# The threshold: when do identical species stop dividing the island evenly? ----
unstable <- function(x) x * (1 - x) * (1 - x + s * x)
dist_critical <- sqrt(var_g / stats::optimize(unstable, c(0, 1), maximum = TRUE)$objective)
flow_total <- real_flow(6.4)
plan_t <- expand.grid(rep = 1:10, species = c(2, 4), dist = c(0, 3, 4.5, 6, 7, 8, 10, 15))
run_threshold <- function(run) {
  isl <- rep(seq_len(nrow(plan_t)), plan_t$species)
  w <- flow_total / plan_t$species[isl] / (n_source * d / (1 - d))
  a <- island_landscape(isl, sequence(plan_t$species), w, 50 - plan_t$dist)
  a$initial[a$sources] <- as.integer(n_source)
  alpha <- matrix(alpha_intra, 4, 4, dimnames = rep(list(colnames(a$initial)), 2))
  set.seed(141e5 + run)
  sim <- simulate_metacommunity(
    a$land, a$traits, alpha, dispersal = d, n_steps = 2000, seed_steps = numeric(0), seed_mean = 0,
    initial = a$initial, immigration = "multinomial", record_steps = seq(1100, 2000, by = 100),
    evolution = evolution_control(genetic_var = var_g, env_var = var_e))
  cbind(run = run, dominants(sim, plan_t))
}
stamp("threshold")
runs <- do.call(rbind, parallel::mclapply(1:16, run_threshold, mc.cores = cores))
threshold <- summarise_runs(runs, c("dist", "species"))
threshold <- cbind(threshold, t(mapply(function(D, k) {
  recursion(rep(flow_total / k, k), 1, D, c(200, rep(1, k - 1)), 40000)[c("share", "lag")]
}, threshold$dist, threshold$species)) |> `colnames<-`(c("theory_share", "theory_lag")))

# G from individuals: infinitesimal model, sexual, lottery for a fixed number of microsites ----
# `offspring`: those of all the sources of an island that reach it, if sources had variance var_g
microsites <- 300
plan_i <- rbind(data.frame(species = 1, offspring = c(4, 8, 16, 32)),
                expand.grid(species = c(1, 4, 16), offspring = c(64, 128)))
plan_i <- plan_i[rep(seq_len(nrow(plan_i)), each = 2), ]
mean_fecundity <- r_max * sqrt(sigma^2 / width)
run_individuals <- function(run) {
  plan <- cbind(plan_i, dist = if (run %% 2) 15 else 8)
  isl <- rep(seq_len(nrow(plan)), plan$species)
  # the variance of a source at equilibrium is a little under var_g
  g_source <- var_g
  for (i in 1:200) {
    g_source <- var_g / 2 + (g_source - g_source^2 / (sigma^2 + g_source + var_e)) / 2
  }
  out_source <- microsites * d * r_max * sqrt(sigma^2 / (sigma^2 + g_source + var_e))
  a <- island_landscape(isl, sequence(plan$species), plan$offspring[isl] / plan$species[isl] /
                          out_source, 50 - plan$dist)
  a$initial[a$sources] <- as.integer(microsites)
  a$initial[seq_len(nrow(plan)), 1] <- as.integer(microsites)
  set.seed(142e5 + run)
  sim <- simulate_individuals(
    a$land, a$traits, a$initial, dispersal = d, n_steps = 300,
    record_steps = seq(200, 300, by = 10),
    evolution = evolution_control(genetic_var = var_g, env_var = var_e),
    control = individual_control(selection = "fecundity", inheritance = "sexual",
                                 microsites = microsites))
  cbind(run = run, dominants(sim, plan))
}

# The theory for it: the whole distribution of breeding values, without assuming that it is
# normal. Selection weights it, the offspring of two random parents are their midpoint plus a
# segregation deviation N(0, var_g / 2), and immigrants are added (infinitesimal model)
step_grid <- 0.25
distribution_theory <- function(offspring, species, dist, n_steps = 300) {
  a <- seq(-20, dist + 20, by = step_grid)
  n_a <- length(a)
  len <- 2^ceiling(log2(2 * n_a))
  fecundity <- function(e) mean_fecundity_at(a, e)
  midparent <- a[1] + (0:(2 * n_a - 2)) * step_grid / 2
  segregation <- outer(a, midparent, function(x, y) stats::dnorm(x - y, 0, sqrt(var_g / 2)))
  offspring_of <- function(p) {
    p <- p / sum(p)
    pairs <- Re(stats::fft(stats::fft(c(p, rep(0, len - n_a)))^2, inverse = TRUE)) / len
    q <- as.numeric(segregation %*% pmax(pairs[seq_len(2 * n_a - 1)], 0))
    q / sum(q)
  }
  normal <- function(mean) {
    p <- stats::dnorm(a, mean, sqrt(var_g))
    p / sum(p)
  }
  source <- normal(dist)
  for (i in 1:60) source <- offspring_of(source * fecundity(dist))
  g_source <- sum(source * (a - sum(source * a))^2)
  arrive <- offspring / species * sum(source * fecundity(dist)) /
    (r_max * sqrt(sigma^2 / (sigma^2 + g_source + var_e)))
  immigrants <- offspring_of(source * fecundity(dist))
  # the first species and one that stands for all the others
  k <- if (species > 1) 2 else 1
  p <- if (k == 1) 1 else c(0.99, 0.01 / (species - 1))
  f <- rep(list(normal(0)), k)
  for (t in seq_len(n_steps)) {
    local <- numeric(k)
    for (i in seq_len(k)) {
      after <- f[[i]] * fecundity(0)
      local[i] <- microsites * p[i] * sum(after) * (1 - d)
      m <- arrive / (local[i] + arrive)
      f[[i]] <- (1 - m) * offspring_of(after) + m * immigrants
    }
    p <- (local + arrive) / sum(c(1, species - 1)[seq_len(k)] * (local + arrive))
  }
  i <- which.max(p)
  mean_a <- sum(f[[i]] * a)
  c(theory_share = p[i], theory_lag = mean_a / dist, theory_g = sum(f[[i]] * (a - mean_a)^2))
}
mean_fecundity_at <- function(a, e) {
  r_max * sqrt(sigma^2 / (sigma^2 + var_e)) * exp(-(a - e)^2 / (2 * (sigma^2 + var_e)))
}

# The same life cycle with a normal distribution: G constant, or G plus what immigrants bring
normal_theory <- function(offspring, species, dist, constant, n_steps = 300) {
  p <- if (species == 1) 1 else c(0.99, rep(0.01 / (species - 1), species - 1))
  x <- rep(0, species)
  after <- function(g) var_g / 2 + (g - g^2 / (sigma^2 + g + var_e)) / 2
  g_source <- var_g
  for (i in 1:200) g_source <- after(g_source)
  g <- rep(g_source, species)
  for (t in seq_len(n_steps)) {
    v <- sigma^2 + g + var_e
    y <- x * (1 - g / v)
    local <- microsites * p * (1 - d) * r_max * sqrt(sigma^2 / v) * exp(-(x * dist)^2 / (2 * v))
    m <- offspring / species / (local + offspring / species)
    if (!constant) g <- (1 - m) * after(g) + m * g_source + m * (1 - m) * (dist * (1 - y))^2
    x <- (1 - m) * y + m
    p <- (local + offspring / species) / sum(local + offspring / species)
  }
  x[which.max(p)]
}
stamp("individuals")
runs <- do.call(rbind, parallel::mclapply(1:64, run_individuals, mc.cores = cores))
dynamic <- summarise_runs(runs, c("dist", "offspring", "species"))
with_rows <- function(f, ...) mapply(f, dynamic$offspring, dynamic$species, dynamic$dist, ...)
dynamic <- cbind(dynamic, t(with_rows(distribution_theory)),
                 constant_lag = with_rows(normal_theory, constant = TRUE),
                 normal_lag = with_rows(normal_theory, constant = FALSE))

# Fit, as the share of variance explained by a prediction without fitted parameters ----
r2 <- function(y, p) 1 - sum((y - p)^2) / sum((y - mean(y))^2)
fit <- c(curve = r2(curve$lag, curve$theory),
         sapply(split(islands, islands$inter), function(z) r2(z$lag, z$theory_lag)) |>
           stats::setNames(paste0("islands_", sort(unique(islands$inter)))),
         dynamic_constant = r2(dynamic$lag, dynamic$constant_lag),
         dynamic_normal = r2(dynamic$lag, dynamic$normal_lag),
         dynamic_distribution = r2(dynamic$lag, dynamic$theory_lag),
         sapply(split(dynamic, dynamic$dist), function(z) r2(z$lag, z$theory_lag)) |>
           stats::setNames(paste0("dynamic_distribution_", sort(unique(dynamic$dist)))))
options(width = 150)
print(round(fit, 4))
cat("critical distance", dist_critical, "\n")
print(round(threshold, 3))
print(round(dynamic, 3))
saveRDS(list(s = s, dist_critical = dist_critical, curve = curve, islands = islands,
             threshold = threshold, dynamic = dynamic, fit = fit),
        "data-raw/genetic_dilution_theory.rds")
stamp("end")

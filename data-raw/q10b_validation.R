# Validation of data-raw/q10b_engine.R: exact against the package in every limit they share,
# and against numerical derivatives for what only the engine has. Run from the package root.
script <- readLines("data-raw/q10_coexistence_evolution.R")
eval(parse(text = script[seq_len(grep("^# Run ----", script) - 1)]))  # make_community(), cells
source("data-raw/q10b_engine.R")

package <- function(com, cell, g, steps, nu, vm) {
  sp <- rownames(com$traits)
  k <- length(sp)
  none <- matrix(0, k, k, dimnames = list(sp, sp))
  alpha <- (none + cell$inter + diag(1 - cell$inter, k)) * alpha_intra
  sim <- simulate_metacommunity(
    com$land, com$traits, alpha, dispersal = cell$dispersal, n_steps = length(steps),
    env_time = com$env_time[, steps], seed_steps = numeric(0),
    initial = matrix(1, n_sites, k, dimnames = list(NULL, sp)), record_steps = length(steps),
    immigration = "multinomial",
    evolution = evolution_control(g, ne_ratio = nu, founder = FALSE, env_var = var_p - g,
                                  mutation_var = vm,
                                  variance_selection = if (is.null(vm)) FALSE else "clonal"),
    trophic = trophic_control(none, deterministic = TRUE, threshold = 1e-300))
  list(n = sim$history[, , 1], p = sim$evolution$genetic, g = sim$evolution$genetic_variance)
}
off <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-8))

# E1: the package's engine, with and without drift and the dynamics of the variance ----
steps <- 1:300
settings <- list(list(nu = Inf, vm = NULL), list(nu = 1, vm = NULL), list(nu = 0.1, vm = NULL),
                 list(nu = 1, vm = 0.01), list(nu = 0.1, vm = 0.1))
worst <- 0
for (id in c(2, 9, 26, 33)) {  # implicit landscapes, constant and fluctuating
  cell <- cells[id, ]
  stopifnot(cell$landscape == "implicit")
  for (h2 in c(0, 0.5)) for (s in settings) {
    if (h2 == 0 && !is.null(s$vm)) next
    set.seed(id)
    com <- make_community(cell)
    k <- nrow(com$traits)
    g <- rep(h2 * var_p, k)
    set.seed(1)
    a <- package(com, cell, g, steps, s$nu, s$vm)
    set.seed(1)
    alpha <- (matrix(cell$inter, k, k) + diag(1 - cell$inter, k)) * alpha_intra
    start <- list(n = matrix(1, n_sites, k),
                  p = matrix(com$traits$optimum, n_sites, k, byrow = TRUE),
                  g = matrix(g, n_sites, k, byrow = TRUE))
    b <- engine(start, com$traits, alpha, com$env_time, cell$dispersal, steps, var_p,
                nu = s$nu, vm = if (!is.null(s$vm)) rep(s$vm, k), fixed_p = FALSE,
                ne_floor = 0)$state
    # below its threshold (1e-300) the package loses the population and its genetic mean
    here <- a$n > 0
    stopifnot(!anyNA(a$p[here]), all(b$n[!here] < 1e-290))
    d <- c(off(b$n, a$n), off(b$p[here], a$p[here]),
           if (!is.null(s$vm)) off(b$g[here], a$g[here]))
    worst <- max(worst, d)
    cat(sprintf("cell %d h2 %.1f nu %s vm %s: %s\n", id, h2, s$nu, format(s$vm),
                paste(signif(d, 2), collapse = " ")))
  }
}
cat("E1 largest relative difference:", worst, if (worst < 1e-6) "PASS" else "FAIL", "\n")

# E2: the crowding against niche_crowding() of the package (omega^2 + 2 P is 2 sigma^2) ----
set.seed(2)
n <- matrix(stats::rexp(30, 0.02), 5)
p <- matrix(stats::runif(30, 0, 100), 5)
alpha <- matrix(0.01, 6, 6)
st <- list(ev = list(sigma = rep(sigma, 6)), alive = 1:6, at = alpha)
theirs <- comdynamite:::niche_crowding(st)(n, p)
tr <- data.frame(optimum = 0, sigma = rep(sigma, 6), r_max = 5)
one <- function(p, selects = FALSE, g = 0, omega = sqrt(2 * sigma^2 - 2 * var_p)) {
  engine(list(n = n, p = p, g = matrix(g, 5, 6)), tr, alpha, matrix(50, 5, 1), 0, 1, var_p,
         omega = omega, selects = selects)$state
}
free <- 5 * sqrt(100 / 120) * exp(-(50 - p)^2 / 240)
mine <- free * n / one(p)$n - 1
e2 <- max(abs(mine / theirs - 1))
cat("E2 largest relative difference:", e2, if (e2 < 1e-10) "PASS" else "FAIL", "\n")

# E3: response of the mean = G x numerical gradient of log fitness, others held fixed ----
omega <- 10
log_w <- function(z, s, i) {
  a <- exp(-(z - p[s, ])^2 / (2 * (omega^2 + 2 * var_p)))
  -(50 - z)^2 / (2 * (sigma^2 + var_p)) - log(1 + sum(0.01 * n[s, ] * a))
}
h <- 1e-4
numeric_gradient <- outer(1:5, 1:6, Vectorize(function(s, i) {
  (log_w(p[s, i] + h, s, i) - log_w(p[s, i] - h, s, i)) / (2 * h)
}))
e3 <- max(abs((one(p, TRUE, 4, omega)$p - p) / 4 - numeric_gradient))
cat("E3 largest difference:", e3, if (e3 < 1e-7) "PASS" else "FAIL", "\n")

# E4: an inert species does not change the residents, and its growth rate does not depend on
# its size without drift ----
cell <- cells[2, ]
set.seed(4)
com <- make_community(cell)
al <- matrix(alpha_intra, 6, 6)
start <- list(n = matrix(1, n_sites, 6), p = matrix(com$traits$optimum, n_sites, 6, byrow = TRUE),
              g = matrix(10, n_sites, 6))
drop6 <- lapply(start, function(x) x[, -6])
go <- function(s, tr, al, size) engine(s, tr, al, com$env_time, cell$dispersal, 1:300, var_p,
                                       omega = 10, selects = TRUE, size = size)
small <- go(start, com$traits, al, c(rep(NA, 5), 1))
large <- go(start, com$traits, al, c(rep(NA, 5), 1e4))
alone <- go(drop6, com$traits[-6, ], al[-6, -6], NULL)
e4 <- max(abs(small$state$n[, -6] - alone$state$n), abs(small$growth[6, ] - large$growth[6, ]))
cat("E4 largest difference:", e4, if (e4 < 1e-8) "PASS" else "FAIL", "\n")

# E5: the version in C++, in every combination of the options, with the same seed ----
worst <- 0
set.seed(5)
com <- make_community(cells[33, ])
al <- matrix(alpha_intra * 0.7, 8, 8)
al[1:5, 1:5] <- (matrix(0.7, 5, 5) + diag(0.3, 5)) * alpha_intra
tr <- com$traits[c(1:5, 6, 6, 6), ]
start <- list(n = matrix(1, n_sites, 8), p = matrix(tr$optimum, n_sites, 8, byrow = TRUE),
              g = matrix(c(rep(10, 7), 0), n_sites, 8, byrow = TRUE))
for (omega in c(Inf, 10)) for (selects in c(FALSE, TRUE)) for (nu in c(Inf, 0.1)) {
  for (vm in list(NULL, rep(0.05, 8))) for (fixed_p in c(TRUE, FALSE)) {
    both <- lapply(list(engine, engine_cpp), function(f) {
      set.seed(9)
      f(start, tr, al, com$env_time, 0.01, 1:200, var_p, omega, selects && is.finite(omega), nu, vm,
        fixed_p, size = c(rep(NA, 5), 10, 1000, 10), record = 50)
    })
    d <- unlist(Map(function(a, b) max(abs(a - b) / pmax(abs(b), 1e-8)),
                    unlist(list(both[[1]]$state, both[[1]][2:3], both[[1]]$kept[[1]]), FALSE),
                    unlist(list(both[[2]]$state, both[[2]][2:3], both[[2]]$kept[[1]]), FALSE)))
    worst <- max(worst, d)
  }
}
cat("E5 largest relative difference:", worst, if (worst < 1e-6) "PASS" else "FAIL", "\n")

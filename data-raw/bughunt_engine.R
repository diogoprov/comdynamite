# ⚙️ Bug hunt, lanes 1 and 2 (plan in dev/estrategia-bugs.md): random combinations of options
# =================================================================================================
# Purpose: look for defects where the past ones were, in combinations of options and in rare
#   states that no test written by hand visits. Every configuration is drawn at random; what
#   is checked is not a number but a relation that must hold for any configuration.
# Inputs: none. The communities are simulated because the simulator itself is the object of
#   the test; no result of this script is about nature.
# Output: a table in the console and data-raw/bughunt_engine.rds (failures with their seed, so
#   that each one can be run again alone).
# Relations:
#   I1 abundances are finite, >= 0 and whole; names of species and sites are kept
#   I2 the same seed gives identical results
#   I3 an option at the value that means "off" is identical to the option left out
#   I4 a run of T steps equals the first T steps of a longer one
#   I5 which steps are recorded does not change the last one
#   I6 deterministic runs do not depend on the order of the species or of the sites
# Run from the root of the package: Rscript data-raw/bughunt_engine.R [n] [cores] [first seed]

# ⚙️ Settings ----
args <- as.integer(commandArgs(TRUE))
n_config <- if (length(args) > 0) args[1] else 400L     # configurations
cores <- if (length(args) > 1) args[2] else 6L          # processes
first_seed <- if (length(args) > 2) args[3] else 1L     # configuration i uses first_seed + i - 1
n_steps <- 60L
tol <- 1e-8  # relative, for I6 only: sums in another order differ in the last digits

suppressMessages(pkgload::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")

# 1. One random configuration ----
# =================================================================================================
# settings of evolution_control(): one trait, several traits, loci, or a variance that changes
draw_evolution <- function(explicit, yes, s) {
  kind <- sample(c("one", "several", "loci", "variance"), 1, prob = c(3, 2, 1, 1))
  g <- sample(c(0, 4), 1)
  args <- list(ne_ratio = sample(c(0.5, Inf), 1), plasticity = sample(c(0, 0.5), 1),
               founder = yes(0.5), env_var = sample(c(0, 2), 1))
  if (kind == "loci") args$loci <- list(n = 10, effect = 5, mutation = sample(c(0, 1e-3), 1)) else
    args$genetic_var <- if (kind == "several") matrix(c(4, 1, 1, 3), 2) * (g > 0) else g
  if (kind == "loci") explicit <- FALSE # loci do not go with selection on immigrants
  if (kind == "variance") {
    args$ne_ratio <- 0.5
    args$genetic_var <- 4
    args$mutation_var <- 0.01
    args$variance_selection <- sample(list(FALSE, TRUE, "sexual"), 1)[[1]]
  }
  # selection on immigrants needs a landscape with positions
  if (explicit && yes(0.4)) {
    args$immigrant_selection <- sample(list(TRUE, "two_class"), 1)[[1]]
  }
  structure(do.call(evolution_control, args), several = kind == "several")
}

draw_config <- function(seed) {
  set.seed(seed)
  yes <- function(p = 0.35) stats::runif(1) < p
  s <- sample(c(1:3, 6), 1)
  m <- sample(c(2, 3, 8), 1)
  sp <- paste0("sp", sample(10:99, s))  # names not in alphabetical order
  si <- paste0("site", seq_len(m))
  explicit <- m > 2 && yes(0.6)
  land <- if (explicit) landscape_points(matrix(stats::runif(2 * m), m), stats::runif(m, 0, 100),
                                         disp_scale = 0.3) else landscape_implicit(m)
  if (!explicit) land$env <- stats::runif(m, 0, 100)
  traits <- data.frame(optimum = stats::runif(s, 0, 100), sigma = stats::runif(s, 5, 40),
                       r_max = stats::runif(s, 1.1, 5), row.names = sp)
  # most random pools die out at once: in 6 of 10 configurations the optima are near the sites
  # and the niches wide, so that communities persist
  if (yes(0.6)) {
    traits$optimum <- sample(land$env, s, TRUE) + stats::rnorm(s, 0, 5)
    traits$sigma <- stats::runif(s, 20, 50)
    traits$r_max <- stats::runif(s, 2.5, 6)
  }
  alpha <- matrix(stats::runif(s^2, 0, 0.05), s, s, dimnames = list(sp, sp))
  diag(alpha) <- 0.05
  a <- list(landscape = land, traits = traits, alpha = alpha,
            dispersal = sample(c(0, 0.01, 0.3, 1), 1), n_steps = n_steps,
            seed_steps = if (yes(0.5)) c(5, 10) else numeric(0),
            initial = matrix(stats::rpois(m * s, sample(c(1, 20), 1)), m, s,
                             dimnames = list(si, sp)),
            immigration = sample(c("poisson", "multinomial"), 1))
  if (yes()) a$extirpation <- sample(c(0.02, 0.5), 1)
  if (yes()) a$disturbance <- sample(c(0.1, 1), 1)
  if (yes()) a$env_time <- matrix(stats::runif(m * n_steps, 0, 100), m, n_steps)
  if (yes()) a$habitat_time <- matrix(stats::runif(m * n_steps) > 0.2, m, n_steps)
  lottery <- yes(0.3)
  if (lottery) {
    a$recruitment <- "lottery"
    a$microsites <- sample(c(5, 100), 1)
    a$initial <- pmin(a$initial, a$microsites %/% s)  # the engine refuses more than fit
    a$mortality <- sample(c(0.3, 1), 1)
  }
  if (yes(0.5)) a$evolution <- draw_evolution(explicit, yes, s)
  several <- isTRUE(attr(a$evolution, "several"))
  if (several) {
    second <- traits
    second$optimum <- stats::runif(s, 0, 100)
    a$traits <- list(x = traits, y = second)
    a$env <- data.frame(x = land$env, y = stats::runif(m, 0, 100))
    if (!is.null(a$env_time)) a$env_time <- list(x = a$env_time, y = a$env_time[, n_steps:1])
  }
  if (!is.null(a$evolution) && !isFALSE(a$evolution$immigrant_selection)) {
    a$immigration <- "poisson"
  }
  if (yes(0.2)) a$pool <- matrix(stats::rbinom(m * s, 1, 0.8), m, s, dimnames = list(si, sp))
  if (yes(0.2)) a$pool_from <- matrix(sample(c(1, 1, 20), m * s, TRUE), m, s,
                                      dimnames = list(si, sp))
  if (!is.null(a$pool)) a$initial <- a$initial * a$pool
  if (!is.null(a$pool_from)) a$initial <- a$initial * (a$pool_from == 1)
  if (yes(0.2)) a$dispersal_time <- stats::runif(n_steps, 0, 2)
  if (yes(0.2)) a$dispersal_site <- matrix(stats::runif(m * n_steps, 0, 2), m, n_steps)
  if (!is.null(a$disturbance) && yes(0.4)) a$disturbance_sensitivity <- stats::runif(s)
  if (explicit && yes(0.3)) {
    a$kernels <- list(near = land$dispersal, far = 1 - diag(m))
    a$kernel_step <- sample(1:2, n_steps, TRUE)
    if (s > 1 && yes(0.4)) {
      a$kernel_step <- cbind(g1 = a$kernel_step, g2 = sample(1:2, n_steps, TRUE))
      a$kernel_group <- sample(c("g1", "g2"), s, TRUE)
    }
  }
  if (!is.null(a$evolution) && yes(0.2)) {
    a$counterfactual <- counterfactual_control(30, adaptation = yes(0.5), gene_flow = yes(0.5),
                                               immigration = yes(0.5), colonisation = yes(0.5),
                                               blocked = sample(c("die", "stay"), 1))
  }
  if (s > 1 && yes(0.4)) {
    # the last species eats some of the others
    prey <- sample(s - 1, sample(s - 1, 1))
    attack <- matrix(0, s, s, dimnames = list(sp, sp))
    attack[s, prey] <- stats::runif(length(prey), 0.001, 0.05)
    a$trophic <- trophic_control(attack, handling = sample(c(0, 0.1), 1), efficiency = 0.3,
                                 mortality = sample(c(0.1, 1), 1),
                                 interference = sample(c(0, 0.2), 1),
                                 trait_attack = if (!is.null(a$evolution) && yes(0.4)) {
                                   stats::setNames(list(list(
                                     vulnerability = function(x) 1 / (1 + (x / 50)^2),
                                     range = c(-1e3, 1e3))), sp[prey[1]])
                                 },
                                 deterministic = yes(0.6))
    if (isTRUE(a$trophic$deterministic) && yes(0.4)) a$dispersal_rule <- "habitat_selection"
  }
  if (!lottery && yes(0.25)) {
    a$dormancy <- dormancy_control(germination = sample(c(0.3, 1), 1), env_cue = yes(0.3),
                                   survival = sample(c(0.5, 0.95), 1))
  }
  a
}

run <- function(a, seed) {
  set.seed(seed)
  suppressWarnings(do.call(simulate_metacommunity, a))
}

with_option <- function(a, name, value) {
  a[[name]] <- value
  a
}

# 2. The relations ----
# =================================================================================================
check_config <- function(seed) {
  a <- draw_config(seed)
  label <- paste(sort(setdiff(names(a), c("landscape", "traits", "alpha", "dispersal", "n_steps",
                                          "seed_steps", "initial", "immigration"))),
                 collapse = "+")
  out <- list(seed = seed, options = label, error = NA_character_)
  base <- tryCatch(run(a, seed), error = identity)
  if (inherits(base, "error")) {
    out$error <- conditionMessage(base)
    return(out)
  }
  same <- function(b, with = base) {
    r <- tryCatch(run(b, seed), error = identity)
    if (inherits(r, "error")) return(paste("error:", conditionMessage(r)))
    identical(unname(r$abundance), unname(with$abundance))
  }
  ab <- base$abundance
  exact <- isTRUE(a$trophic$deterministic)
  out$I1_values <- all(is.finite(ab)) && all(ab >= 0) && (exact || all(ab == round(ab)))
  out$I1_names <- identical(dimnames(ab), dimnames(a$initial))
  out$I1_components <- !anyDuplicated(names(base))
  out$I2_seed <- same(a)
  m <- nrow(a$initial)
  ones <- matrix(1, m, ncol(a$initial), dimnames = dimnames(a$initial))
  several <- !is.data.frame(a$traits)
  off <- list(pool = ones, pool_from = ones, dispersal_time = rep(1, n_steps),
              dispersal_site = matrix(1, m, n_steps), disturbance_sensitivity = 1,
              extirpation = 0, disturbance = 0, disperser_survival = 1,
              habitat_time = matrix(TRUE, nrow(a$initial), n_steps),
              env_time = if (several) lapply(a$env, matrix, m, n_steps) else
                matrix(a$landscape$env, m, n_steps))
  if (!is.null(a$landscape$dispersal) && is.null(a$kernels)) {
    one <- a
    one$kernels <- list(a$landscape$dispersal)
    one$kernel_step <- rep(1, n_steps)
    out$I3_kernels <- same(one)
  }
  if (!is.null(a$evolution) && is.null(a$counterfactual)) {
    out$I3_counterfactual_all_on <- same(with_option(a, "counterfactual",
                                                     counterfactual_control(30)))
  }
  for (o in names(off)) {
    if (!is.null(a[[o]])) next
    out[[paste0("I3_", o)]] <- same(with_option(a, o, off[[o]]))
  }
  # I4: the same draws, longer run, recorded at every step
  long <- a
  long$n_steps <- n_steps + 15L
  pad <- function(x) {
    if (is.list(x)) lapply(x, pad) else cbind(x, x[, rep(ncol(x), 15), drop = FALSE])
  }
  for (o in c("env_time", "habitat_time", "dispersal_site")) {
    if (!is.null(a[[o]])) long[[o]] <- pad(a[[o]])
  }
  if (!is.null(a$dispersal_time)) long$dispersal_time <- c(a$dispersal_time, rep(1, 15))
  if (!is.null(a$kernel_step)) {
    long$kernel_step <- if (is.matrix(a$kernel_step)) {
      rbind(a$kernel_step, a$kernel_step[rep(1, 15), ])
    } else c(a$kernel_step, rep(1, 15))
  }
  long$record_steps <- n_steps
  short <- a
  short$record_steps <- n_steps
  s_run <- tryCatch(run(short, seed), error = identity)
  l_run <- tryCatch(run(long, seed), error = identity)
  if (inherits(s_run, "error") || inherits(l_run, "error")) {
    out$I4_prefix <- paste("error:", conditionMessage(if (inherits(s_run, "error")) s_run else l_run))
  } else {
    out$I4_prefix <- identical(unname(s_run$abundance),
                               unname(l_run$history[, , dim(l_run$history)[3]]) |>
                                 array(dim(s_run$abundance)))
  }
  some <- a
  some$record_steps <- c(7, 31, n_steps)
  r <- tryCatch(run(some, seed), error = identity)
  out$I5_record <- if (inherits(r, "error")) paste("error:", conditionMessage(r)) else
    identical(unname(r$abundance), unname(base$abundance))
  # allele frequencies stay between 0 and 1; genetic means exist where there are individuals
  if (!is.null(a$evolution)) {
    e <- base$evolution
    if (!is.null(e$allele_frequency)) {
      q <- e$allele_frequency
      out$I1_alleles <- all(q >= 0 & q <= 1, na.rm = TRUE)
    }
    g <- if (length(dim(e$genetic)) == 3) e$genetic[, , 1, drop = FALSE] else e$genetic
    out$I1_genetic <- all(is.na(as.vector(g)) == (as.vector(ab) == 0))
    if (!is.null(e$genetic_variance)) {
      out$I1_variance <- all(e$genetic_variance >= 0, na.rm = TRUE)
    }
  }
  # reordering is written for the options below only
  plain <- c("landscape", "traits", "alpha", "dispersal", "n_steps", "seed_steps", "initial",
             "immigration", "env_time", "habitat_time", "evolution", "trophic", "recruitment",
             "microsites", "mortality", "dormancy", "dispersal_rule")
  if (exact && !several && all(names(a) %in% plain) && is.null(a$landscape$coords) &&
        is.null(a$extirpation) && is.null(a$disturbance) && !length(a$seed_steps) &&
        (is.null(a$evolution) || (is.infinite(a$evolution$ne_ratio) && !a$evolution$founder))) {
    # with founder = TRUE the means of the founders are drawn, also in a deterministic run
    b <- a
    i <- rev(seq_len(nrow(a$initial)))
    j <- rev(seq_len(ncol(a$initial)))
    b$landscape$env <- a$landscape$env[i]
    b$traits <- a$traits[j, , drop = FALSE]
    b$alpha <- a$alpha[j, j, drop = FALSE]
    b$initial <- a$initial[i, j, drop = FALSE]
    rownames(b$initial) <- rownames(a$initial)
    for (o in c("env_time", "habitat_time")) if (!is.null(a[[o]])) b[[o]] <- a[[o]][i, , drop = FALSE]
    r <- tryCatch(run(b, seed), error = identity)
    out$I6_order <- if (inherits(r, "error")) paste("error:", conditionMessage(r)) else
      isTRUE(all.equal(unname(r$abundance[i, j, drop = FALSE]), unname(base$abundance),
                       tolerance = tol))
  }
  out
}
# 3. Run and report ----
# =================================================================================================
cat(stamp(), "running", n_config, "configurations on", cores, "cores\n")
seeds <- first_seed + seq_len(n_config) - 1L
res <- parallel::mclapply(seeds, function(i) {
  tryCatch(check_config(i), error = function(e) {
    list(seed = i, options = NA, error = paste("SCRIPT:", conditionMessage(e)))
  })
}, mc.cores = cores)

relations <- unique(unlist(lapply(res, function(r) grep("^I[1-6]_", names(r), value = TRUE))))
long <- do.call(rbind, lapply(res, function(r) {
  k <- intersect(relations, names(r))
  if (length(k) == 0) return(NULL)
  data.frame(seed = r$seed, options = r$options, relation = k,
             result = vapply(r[k], as.character, ""), row.names = NULL)
}))
cat("\nrefused or stopped before any relation:\n")
errors <- vapply(res, function(r) r$error, "")
print(sort(table(substr(errors[!is.na(errors)], 1, 150)), decreasing = TRUE))
cat("\nrelations (TRUE = holds):\n")
print(table(long$relation, ifelse(long$result %in% c("TRUE", "FALSE"), long$result, "error")))
failures <- long[long$result != "TRUE", ]
# one line per relation and result, with the first seeds to run again
if (nrow(failures) > 0) {
  for (g in split(failures, paste(failures$relation, substr(failures$result, 1, 110)))) {
    cat(g$relation[1], "|", substr(g$result[1], 1, 110), "| n =", nrow(g), "| seeds",
        utils::head(g$seed, 5), "\n")
  }
}
saveRDS(list(date = stamp(), n_config = n_config, first_seed = first_seed,
             version = as.character(utils::packageVersion("comdynamite")),
             errors = errors[!is.na(errors)], failures = failures,
             counts = table(long$relation, long$result == "TRUE")),
        "data-raw/bughunt_engine.rds")
cat(stamp(), "done\n")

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
draw_config <- function(seed) {
  set.seed(seed)
  yes <- function(p = 0.35) stats::runif(1) < p
  s <- sample(c(1:3, 6), 1)
  m <- sample(c(2, 3, 8), 1)
  sp <- paste0("sp", sample(10:99, s))  # names not in alphabetical order
  si <- paste0("site", seq_len(m))
  land <- landscape_implicit(m)
  land$env <- stats::runif(m, 0, 100)
  traits <- data.frame(optimum = stats::runif(s, 0, 100), sigma = stats::runif(s, 5, 40),
                       r_max = stats::runif(s, 1.1, 5), row.names = sp)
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
  if (yes(0.4)) {
    a$evolution <- evolution_control(genetic_var = sample(c(0, 4), 1),
                                     ne_ratio = sample(c(0.5, Inf), 1),
                                     plasticity = sample(c(0, 0.5), 1),
                                     immigrant_selection = yes(0.3), founder = yes(0.5))
    if (isTRUE(a$evolution$immigrant_selection)) a$immigration <- "poisson"
  }
  if (s > 1 && yes(0.4)) {
    # the last species eats some of the others
    prey <- sample(s - 1, sample(s - 1, 1))
    attack <- matrix(0, s, s, dimnames = list(sp, sp))
    attack[s, prey] <- stats::runif(length(prey), 0.001, 0.05)
    a$trophic <- trophic_control(attack, handling = sample(c(0, 0.1), 1), efficiency = 0.3,
                                 mortality = sample(c(0.1, 1), 1),
                                 interference = sample(c(0, 0.2), 1),
                                 deterministic = yes(0.6))
    if (isTRUE(a$trophic$deterministic) && yes(0.4)) a$dispersal_rule <- "habitat_selection"
  }
  if (!lottery && yes(0.25)) {
    a$dormancy <- dormancy_control(germination = sample(c(0.3, 1), 1),
                                   survival = sample(c(0.5, 0.95), 1))
  }
  a
}

run <- function(a, seed) {
  set.seed(seed)
  suppressWarnings(do.call(simulate_metacommunity, a))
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
  out$I1_names <- setequal(colnames(ab), rownames(a$traits))
  out$I1_components <- !anyDuplicated(names(base))
  out$I2_seed <- same(a)
  off <- list(extirpation = 0, disturbance = 0, disperser_survival = 1,
              habitat_time = matrix(TRUE, nrow(a$initial), n_steps),
              env_time = matrix(a$landscape$env, nrow(a$initial), n_steps))
  for (o in names(off)) {
    if (!is.null(a[[o]])) next
    out[[paste0("I3_", o)]] <- same(utils::modifyList(a, off[o]))
  }
  # I4: the same draws, longer run, recorded at every step
  long <- a
  long$n_steps <- n_steps + 15L
  pad <- function(x) cbind(x, x[, rep(ncol(x), 15), drop = FALSE])
  for (o in c("env_time", "habitat_time")) if (!is.null(a[[o]])) long[[o]] <- pad(a[[o]])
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
  if (exact && is.null(a$extirpation) && is.null(a$disturbance) && !length(a$seed_steps) &&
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
print(utils::head(failures[order(failures$relation), ], 40), row.names = FALSE)
saveRDS(list(date = stamp(), n_config = n_config, first_seed = first_seed,
             version = as.character(utils::packageVersion("comdynamite")),
             errors = errors[!is.na(errors)], failures = failures,
             counts = table(long$relation, long$result == "TRUE")),
        "data-raw/bughunt_engine.rds")
cat(stamp(), "done\n")

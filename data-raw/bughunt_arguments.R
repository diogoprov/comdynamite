# 🔎 Bug hunt, lane 4: arguments that change nothing
# Purpose: find arguments that are accepted and then ignored. Part 1 lists the formal arguments
#   of every exported function that its body never uses. Part 2 turns options of
#   simulate_metacommunity() on, one at a time, in random valid configurations and counts the
#   contexts in which the result is identical and no message is given.
# Inputs: none; the configurations come from data-raw/bughunt_engine.R and are simulated because
#   the simulator is the object of the test.
# Outputs: tables printed to the console. A pair (option, context) without effect is a question
#   to answer from the help page, not a bug by itself.
# Usage: Rscript data-raw/bughunt_arguments.R [n] [cores] [first seed], from the package root

# ⚙️ Settings ----
# =================================================================================================
settings <- as.integer(commandArgs(TRUE))
n_config <- if (length(settings) > 0) settings[1] else 1000L
n_cores <- if (length(settings) > 1) settings[2] else 4L
first_seed <- if (length(settings) > 2) settings[3] else 1L
min_cases <- 15 # contexts with fewer accepted configurations are not judged

engine <- readLines("data-raw/bughunt_engine.R")
commandArgs <- function(...) character(0) # the engine script must not read these settings
eval(parse(text = engine[seq_len(grep("^# 3. Run", engine) - 1)]))

# 1. Formal arguments that the body never uses ----
# =================================================================================================
ns <- asNamespace("comdynamite")
for (f in getNamespaceExports(ns)) {
  fun <- get(f, ns)
  if (!is.function(fun) || "UseMethod" %in% all.names(body(fun))) next
  used <- c(all.names(body(fun)), unlist(lapply(formals(fun), all.names)))
  # match.call(), environment() and sys.function() can use arguments without naming them
  if (any(c("match.call", "environment", "sys.call") %in% used)) next
  unused <- setdiff(names(formals(fun)), c(used, "..."))
  if (length(unused)) cat("not used:", f, "->", toString(unused), "\n")
}

# 2. Options turned on, one at a time ----
# =================================================================================================
switch_on <- function(a, seed) {
  set.seed(seed + 5e5)
  m <- nrow(a$initial)
  s <- ncol(a$initial)
  steps <- a$n_steps
  on <- list(dispersal = 0.15, seed_mean = 3, extirpation = 0.2, disperser_survival = 0.3,
             dispersal_time = stats::runif(steps, 0, 0.8),
             dispersal_site = matrix(stats::runif(m * steps, 0, 0.8), m),
             pool_from = matrix(25, m, s, dimnames = dimnames(a$initial)),
             pool = matrix(rep(0:1, length.out = m * s), m, s, dimnames = dimnames(a$initial)),
             habitat_time = matrix(stats::runif(m * steps) < 0.8, m),
             disturbance = matrix(stats::runif(m * steps) < 0.2, m))
  if (!is.null(a$mortality)) on$mortality <- a$mortality * 0.5
  if (!is.null(a$microsites)) on$microsites <- a$microsites * 2
  if (!is.null(a$disturbance)) on$disturbance_sensitivity <- 0.3
  for (o in c("evolution", "dormancy", "trophic")) {
    for (arg in names(a[[o]])) {
      value <- a[[o]][[arg]]
      if (is.numeric(value) && length(value) == 1 && is.finite(value)) {
        on[[paste0(o, "$", arg)]] <- if (value == 0) 0.3 else value * 0.6
      }
    }
  }
  on
}
one <- function(seed) {
  a <- tryCatch(draw_config(seed), error = function(e) NULL)
  if (is.null(a)) return(NULL)
  a$record_steps <- seq_len(a$n_steps) # a brief effect also counts; runs almost empty are skipped
  base <- tryCatch(run(a, seed), error = function(e) NULL)
  if (is.null(base) || mean(base$history > 0) * length(base$abundance) < 3) return(NULL)
  on <- switch_on(a, seed)
  out <- lapply(names(on), function(o) {
    b <- a
    part <- strsplit(o, "$", fixed = TRUE)[[1]]
    if (length(part) == 2) b[[part[1]]][[part[2]]] <- on[[o]] else b[[o]] <- on[[o]]
    said <- FALSE
    x <- tryCatch(withCallingHandlers({
      set.seed(seed)
      do.call(simulate_metacommunity, b)
    }, warning = function(w) {
      said <<- TRUE
      invokeRestart("muffleWarning")
    }), error = function(e) NULL)
    if (is.null(x)) return(NULL)
    kind <- if (is.null(a$evolution)) "none" else if (!is.null(a$evolution$loci)) "loci" else
      if (isTRUE(attr(a$evolution, "several"))) "several" else "one"
    data.frame(option = o, same = identical(x$history, base$history) &&
                 identical(x$evolution$genetic, base$evolution$genetic), said = said,
               evolution = kind, trophic = if (is.null(a$trophic)) "no" else
                 if (isTRUE(a$trophic$deterministic)) "deterministic" else "stochastic",
               lottery = identical(a$recruitment, "lottery"), dormancy = !is.null(a$dormancy),
               habitat = identical(a$dispersal_rule, "habitat_selection"),
               explicit = !is.null(a$landscape$dispersal))
  })
  do.call(rbind, out)
}
res <- do.call(rbind, parallel::mclapply(first_seed + seq_len(n_config) - 1, one,
                                         mc.cores = n_cores))
cat("\nshare of configurations in which the option changed nothing, without a warning:\n")
res$silent <- res$same & !res$said
print(round(sort(tapply(res$silent, res$option, mean), decreasing = TRUE), 2))
cat("\ncontexts in which it never changed anything:\n")
for (v in c("evolution", "trophic", "lottery", "dormancy", "habitat", "explicit")) {
  tab <- stats::aggregate(silent ~ option + get(v), res, function(x) c(mean(x), length(x)))
  hit <- tab$silent[, 1] == 1 & tab$silent[, 2] >= min_cases
  for (i in which(hit)) cat(tab$option[i], "with", v, "=", as.character(tab[i, 2]), "\n")
}

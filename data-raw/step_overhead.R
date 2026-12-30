# How much of a step of simulate_metacommunity() is overhead of R, and what two changes save.
# Nothing in R/ is touched: the functions are replaced in the loaded namespace, in this session.
# Inputs: none. Output: ms per step, printed, and whether the results stay identical.
# Run from the package root: Rscript data-raw/step_overhead.R  (about 1 minute)
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)

# Settings ----
cases <- data.frame(sites = c(25, 25, 100, 400), species = c(6, 6, 20, 50),
                    evolution = c(FALSE, TRUE, TRUE, TRUE), steps = c(1000, 1000, 300, 60))
n_times <- 7  # the median is reported

# Runs ----
make_run <- function(sites, species, evolution, steps) {
  sp <- paste0("s", seq_len(species))
  traits <- data.frame(optimum = seq(5, 95, length.out = species), sigma = 10, r_max = 5,
                       row.names = sp)
  alpha <- matrix(0.005, species, species, dimnames = list(sp, sp))
  diag(alpha) <- 0.01
  land <- landscape_implicit(sites)
  function() {
    set.seed(3)  # the same draws every time, so that the results can be compared
    suppressWarnings(simulate_metacommunity(
      land, traits, alpha, dispersal = 0.01, n_steps = steps,
      evolution = if (evolution) evolution_control(stats::setNames(rep(5, species), sp),
                                                   ne_ratio = 0.1)
    ))
  }
}
runs <- do.call(Map, c(f = make_run, unname(as.list(cases))))
time_all <- function(label) {
  ms <- mapply(function(f, steps) {
    f()
    stats::median(replicate(n_times, system.time(f())[["elapsed"]])) / steps * 1000
  }, runs, cases$steps)
  cat(sprintf("%-24s", label), sprintf("%7.3f", ms), "\n")
}
reference <- lapply(runs, function(f) f())
check <- function() {
  same <- mapply(function(f, r) isTRUE(all.equal(f(), r, tolerance = 0)), runs, reference)
  cat("  identical results:", same, "\n")
}
time_all("today")

# Change 1: the blocks eval(quote({...}), st) compiled once ----
# R compiles functions, but not quoted code: today each block is interpreted at every step.
ns <- asNamespace("comdynamite")
is_block <- function(x) {
  identical(x[[1]], quote(eval)) && length(x) >= 3 && is.call(x[[2]]) &&
    identical(x[[2]][[1]], quote(quote))
}
compile_blocks <- function(x) {
  if (is_block(x)) {
    code <- compiler::compile(x[[2]][[2]], env = ns, options = list(suppressAll = TRUE))
    x[[2]] <- as.call(list(quote(quote), code))
    return(x)
  }
  for (i in seq_along(x)) if (is.call(x[[i]])) x[[i]] <- compile_blocks(x[[i]])
  x
}
steps <- grep("^mc_(?!setup|dynamics|order)", ls(ns, all.names = TRUE), value = TRUE,
              perl = TRUE)
for (name in steps) {
  f <- get(name, ns)
  if (is.function(f) && is.call(body(f))) {
    body(f) <- compile_blocks(body(f))
    unlockBinding(name, ns)
    assign(name, f, ns)
  }
}
time_all("blocks compiled")
check()

# Change 2: sweep() by column without aperm() ----
by_column <- function(x, MARGIN, STATS, FUN = "-", ...) {
  if (length(dim(x)) == 2 && identical(as.numeric(MARGIN), 2) && length(STATS) == ncol(x)) {
    return(match.fun(FUN)(x, rep(STATS, each = nrow(x))))
  }
  base::sweep(x, MARGIN, STATS, FUN, ...)
}
assign("sweep", by_column, parent.env(ns))
time_all("and sweep() by rep()")
check()

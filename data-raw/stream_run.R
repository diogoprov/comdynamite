# Package A, question 16: simulations on the four stream networks of Green et al. (2022), with
# the real positions and environment. Criteria: dev/criterios-riachos-pergunta-16.md.
#
#   FIELD=<folder with the data> Rscript data-raw/stream_run.R      PILOT=1 for its own seeds
#
# One job: the six models (twice the two with evolution) on the river. Jobs up to 500 also run
# the control without position: sorting and evolution with the same dispersal among all sites.
source("data-raw/mono_engine.R")
source("data-raw/stream_design.R")

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "16"))
reps <- as.integer(Sys.getenv("REPS", if (pilot) "16" else "1000"))
field_dir <- Sys.getenv("FIELD", "data-raw/mono_empirical")
spacing <- 400                       # metres between the sites that were not sampled
share_tributary <- 0.3
n_control <- 500L
models <- c("sorting", "priority", "broad", "plastic", "evolution", "evolution", "both", "both")
seed0 <- 8e6 + if (pilot) 5e5 else 0
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("streams", if (pilot) "_pilot" else ""))
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)
field <- read_streams(field_dir)
n_field <- length(field$site)

# Networks: sampled sites, sites between them and random short tributaries ----
make_network <- function(k) {
  head <- field$head[field$network == k]
  fill <- seq(0, max(head), by = spacing)
  fill <- fill[vapply(fill, function(a) min(abs(a - head)) > spacing / 2, TRUE)]
  main <- data.frame(head = c(head, fill), field = c(which(field$network == k),
                                                    rep(NA, length(fill))))
  main <- main[order(-main$head), ]                          # outlet first
  m <- nrow(main)
  joins <- which(stats::runif(m) < share_tributary)
  net <- data.frame(downstream = c(NA, seq_len(m - 1), joins),
                    length = c(0, pmax(-diff(main$head), 1), rep(spacing, length(joins))))
  list(net = net, field = c(main$field, rep(NA, length(joins))),
       head = c(main$head, main$head[joins]))
}

make_streams <- function(par, implicit) {
  parts <- lapply(unique(field$network), make_network)
  n <- sum(vapply(parts, function(p) nrow(p$net), 1L))
  kernel <- matrix(0, n, n)
  at <- 0L
  env <- numeric(0)
  z <- (field$x - mean(field$x)) / stats::sd(field$x)
  for (p in parts) {
    i <- at + seq_len(nrow(p$net))
    kernel[i, i] <- landscape_river(p$net, env = rep(0, length(i)), scale_down = par$scale,
                                    scale_up = par$scale / par$asymmetry)$dispersal
    known <- !is.na(p$field)
    # gradient of the sites not sampled: interpolated along the river
    v <- stats::approx(p$head[known], z[p$field[known]], p$head, rule = 2, ties = mean)$y
    v[known] <- z[p$field[known]]
    env <- c(env, v)
    at <- at + length(i)
  }
  real <- par$rho_env * env + sqrt(1 - par$rho_env^2) * stats::rnorm(n)
  env <- 50 + real * par$width / sqrt(12)
  land <- if (implicit) landscape_implicit(n) else landscape_matrix(kernel, env)
  land$env <- env
  list(land = land, field = unlist(lapply(parts, `[[`, "field")), n = n)
}

draw <- function(model) {
  evolves <- model %in% c("evolution", "both")
  list(h2 = if (evolves) stats::runif(1, 0.1, 0.6) else 0,
       plasticity = switch(model, plastic = stats::runif(1, 0.1, 0.6),
                           both = stats::runif(1, -0.4, 0.6), 0),
       dispersal = 10^stats::runif(1, -3, -1),
       sigma = if (model == "broad") stats::runif(1, 40, 80) else stats::runif(1, 7, 15),
       width = stats::runif(1, 40, 100),
       inter = if (model == "priority") stats::runif(1, 1.1, 1.5) else stats::runif(1, 0.5, 1),
       pool = round(stats::runif(1, 1, 2) * field$n_taxa),
       scale = 200 * 25^stats::runif(1), asymmetry = 4^stats::runif(1),
       rho_env = stats::runif(1, 0.5, 1))
}

one <- function(model, seed, implicit = FALSE) {
  set.seed(seed)
  par <- draw(model)
  n_sp <<- as.integer(par$pool)
  s <- make_streams(par, implicit)
  env <- s$land$env
  com <- list(n = s$n, optimum = (seq_len(n_sp) - stats::runif(n_sp)) / n_sp * 100, env = env,
              founder = sample(n_sp, s$n, replace = TRUE))
  sim <- run_mono(com, s$land, par$h2, par$dispersal, seed + 1e9, sigma = par$sigma,
                  inter = par$inter, plasticity = par$plasticity)
  site <- site_index(sim, par$dispersal, sigma = par$sigma, inter = par$inter,
                     plasticity = par$plasticity)
  i <- match(seq_len(n_field), s$field)
  y <- sim$abundance[i, ]
  set.seed(seed + 5e8)
  count <- round(stats::runif(1, 200, 2000))                 # individuals sorted per site
  for (k in which(rowSums(y) > 0)) y[k, ] <- stats::rmultinom(1, count, y[k, ])
  keep <- rowSums(y) > 0
  y <- y[keep, colSums(y) > 0, drop = FALSE]
  small <- ncol(y) < 3 || sum(keep) < 60
  st <- if (small) {
    stats::setNames(rep(NA_real_, 14), c(position_names, unlist(stat_groups[1:2])))
  } else {
    c(position_stats(y, field$x[keep], field$head[keep], field$network[keep]),
      empirical_stats(y, NULL, field$x[keep]))
  }
  top <- upstream(field$head, field$network) > 0.55      # about the upper third of the ranks
  m <- site$monopolized[i]
  data.frame(model = model, implicit = implicit, par, sites = s$n, kept = sum(keep),
             species = ncol(y), alpha = mean(rowSums(y > 0)), small = small,
             m = mean(m), d_m = mean(m[top]) - mean(m[!top]), t(st))
}

run_job <- function(i) {
  file <- file.path(jobs_dir, sprintf("job_%05d.rds", i))
  if (file.exists(file)) return("skipped")
  tryCatch({
    t0 <- proc.time()[["elapsed"]]
    out <- lapply(seq_along(models), function(k) one(models[k], (seed0 + i) * 10 + k))
    if (i <= n_control) {
      out <- c(out, list(one("sorting", (seed0 + i) * 10 + 9, TRUE),
                         one("evolution", (seed0 + i) * 10, TRUE)))
    }
    save_job(cbind(job = i, seconds = proc.time()[["elapsed"]] - t0, do.call(rbind, out)), file)
    "done"
  }, error = function(e) paste("ERROR job", i, conditionMessage(e)))
}

stamp("start streams", if (pilot) "(pilot)", reps, "jobs,", cores, "cores;", field$n_taxa,
      "taxa; first axis", round(summary(field$pca)$importance[2, 1], 2))
status <- unlist(parallel::mclapply(seq_len(reps), run_job, mc.cores = cores,
                                    mc.preschedule = FALSE))
failed <- !status %in% c("done", "skipped")
stamp("end streams", sum(status == "done"), "done,", sum(status == "skipped"), "skipped,",
      sum(failed), "failed")
if (any(failed)) {
  print(utils::head(unique(status[failed]), 5))
  quit(status = 1)
}

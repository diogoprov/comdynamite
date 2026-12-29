# Question 5 of dev/perguntas-em-aberto.md: how many visits per site does ABC need to recover
# the assembly parameters without modelling detection, and when is it worth modelling it? The
# design is that of data-raw/abc_detection.R: tree of 30 species, grid of 25 sites, the same
# priors and model, series of five surveys, detection drawn on the log scale between 0.02 and
# 0.5. Each simulation is surveyed once with up to ten visits (observe_detection(record =
# "visits")), and the record of 1, 2, 3, 5, 7 and 10 visits takes the largest count over the
# first visits, so that the records of one simulation are nested, as in a survey that adds
# visits. For each number of visits, two fits are scored on the same pseudo-observations, the
# last N_TEST rows of the table:
#   detection in the table: fitted on the rows before them, with log_detection as a fifth
#     parameter, as in abc_detection.R;
#   detection ignored: the table of perfect detection of abc_recovery.R, fitted to the
#     imperfectly detected pseudo-observations, for the four parameters.
# Questions set before running:
# (i) for each fit and parameter, the smallest number of visits at which it is recoverable
#     (R2 >= 0.5 and coverage >= 85%, the criterion of abc_recovery.R);
# (ii) how the bias and coverage of the fit that ignores detection change with the number of
#     visits, overall and in three bins of true detection (the thirds of the prior on the log
#     scale).
# The file keeps the scores and not the table of simulations (14 MB), which the seed remakes in
# about 17 minutes with 8 cores; TABLE gives a path to save it, for data-raw/abc_large_test.R.
# RUN LOG 2026-12-29 12:02 America/Campo_Grande: 20 000 + 200 simulations; simulation 17.4 min,
# forests 14.7 min. (i) With detection in the table, the five parameters are recoverable with one
# visit. Ignoring detection, inter_max and lambda with one, log_dispersal with five and
# sigma_mean with none up to ten. With 2000 test cases (post hoc), log_dispersal needs seven.
# (ii) See dev/ROADMAP.md, item 2zzzm.
# Run from the root of the package after abc_recovery.R. N_REF, N_TEST, CORES and NTREE change
# the size; VISITS the numbers of visits, separated by commas; OUTPUT the file.
suppressMessages(devtools::load_all(".", quiet = TRUE))
n_ref <- as.integer(Sys.getenv("N_REF", "20000"))
n_test <- as.integer(Sys.getenv("N_TEST", "200"))
cores <- as.integer(Sys.getenv("CORES", "6"))
ntree <- as.integer(Sys.getenv("NTREE", "500"))
visits <- as.integer(strsplit(Sys.getenv("VISITS", "1,2,3,5,7,10"), ",")[[1]])
output <- Sys.getenv("OUTPUT", "data-raw/abc_visits.rds")

set.seed(20261107)
fixed <- list(tree = treeshapesim::sim_tree_shape(30), landscape = landscape_grid(side = 5))
prior <- list(log_dispersal = log10(c(0.001, 0.5)), inter_max = c(0, 1), sigma_mean = c(2, 30),
              lambda = c(0, 1), log_detection = log10(c(0.02, 0.5)))
one_run <- function(scenario, shared) {
  sim <- simulate_metacommunity(shared$landscape,
                                species_traits(shared$tree, scenario$lambda,
                                               sigma_mean = scenario$sigma_mean, sigma_sd = 2),
                                competition_matrix(shared$tree, "phylo",
                                                   inter_max = scenario$inter_max),
                                dispersal = 10^scenario$log_dispersal, n_steps = 1000,
                                record_steps = seq(800, 1000, by = 50))
  observe_detection(sim, 10^scenario$log_detection, visits = max(visits), record = "visits")
}
# the record of the first `v` visits: the largest count over them
first_visits <- function(obs, v) {
  out <- obs
  out$series <- apply(obs$series_visits[, , , seq_len(v), drop = FALSE], 1:3, max)
  out$comm <- apply(obs$comm_visits[, , seq_len(v), drop = FALSE], 1:2, max)
  out$series_visits <- NULL
  out$comm_visits <- NULL
  out
}
summarise <- function(obs, shared) {
  unlist(lapply(visits, function(v) {
    s <- summary_stats(first_visits(obs, v), shared$tree, n_null = 49)
    stats::setNames(s, paste0("v", v, "__", names(s)))
  }))
}
future::plan(future::multicore, workers = cores)
started <- Sys.time()
table <- abc_table(prior, one_run, n = n_ref + n_test, setup = function() fixed,
                   summarise = summarise, seed = 2043)
future::plan(future::sequential)
minutes_sim <- as.numeric(difftime(Sys.time(), started, units = "mins"))

# the table of one number of visits, with the statistics named as in summary_stats()
table_of <- function(v) {
  prefix <- paste0("v", v, "__")
  columns <- attr(table, "statistics")[startsWith(attr(table, "statistics"), prefix)]
  out <- as.data.frame(table)[c(names(prior), columns)]
  names(out) <- sub(prefix, "", names(out), fixed = TRUE)
  attr(out, "prior") <- prior
  attr(out, "parameters") <- names(prior)
  attr(out, "statistics") <- sub(prefix, "", columns, fixed = TRUE)
  class(out) <- class(table)
  out
}
is_test <- seq_len(nrow(table)) > n_ref
four <- setdiff(names(prior), "log_detection")
bins <- cut(as.data.frame(table)$log_detection[is_test],
            seq(prior$log_detection[1], prior$log_detection[2], length.out = 4),
            labels = c("low", "middle", "high"), include.lowest = TRUE)
score <- function(fit, pseudo, parameters, label, v, bin = rep("all", nrow(pseudo))) {
  ok <- rowSums(!is.finite(as.matrix(pseudo[fit$statistics]))) == 0
  d <- pseudo[ok, ]
  bin <- bin[ok]
  est <- predict(fit, d, cores = cores)
  do.call(rbind, lapply(parameters, function(p) {
    e <- est[est$parameter == p, ]
    e$truth <- d[[p]]
    do.call(rbind, lapply(unique(as.character(bin)), function(b) {
      x <- e[bin == b, ]
      range <- diff(prior[[p]])
      covered <- x$truth >= x$low & x$truth <= x$high
      r2 <- 1 - sum((x$truth - x$estimate)^2) / sum((x$truth - mean(x$truth))^2)
      data.frame(visits = v, fit = label, detection = b, parameter = p, n = nrow(x), r2 = r2,
                 bias = mean(x$estimate - x$truth) / range, coverage = mean(covered),
                 width = mean(x$high - x$low) / range,
                 recoverable = r2 >= 0.5 & mean(covered) >= 0.85,
                 conservative = mean(covered) > 0.95)
    }))
  }))
}
started <- Sys.time()
perfect <- readRDS("data-raw/abc_recovery.rds")$table
perfect_fit <- abc_fit(perfect, ntree = ntree, cores = cores)
results <- do.call(rbind, lapply(visits, function(v) {
  tv <- table_of(v)
  train <- tv[!is_test, ]
  attributes(train)[c("prior", "parameters", "statistics")] <-
    attributes(tv)[c("prior", "parameters", "statistics")]
  pseudo <- as.data.frame(tv)[is_test, ]
  with_detection <- abc_fit(train, ntree = ntree, cores = cores)
  rbind(score(with_detection, pseudo, names(prior), "detection in the table", v),
        score(perfect_fit, pseudo, four, "detection ignored", v),
        score(perfect_fit, pseudo, four, "detection ignored", v, as.character(bins)))
}))
minutes_fit <- as.numeric(difftime(Sys.time(), started, units = "mins"))
overall <- results[results$detection == "all", ]
# (i) the smallest number of visits at which each parameter is recoverable, NA if never
needed <- do.call(rbind, lapply(split(overall, list(overall$fit, overall$parameter), drop = TRUE),
                                function(x) {
  ok <- x$visits[x$recoverable]
  data.frame(fit = x$fit[1], parameter = x$parameter[1],
             visits_needed = if (length(ok)) min(ok) else NA_integer_)
}))
rownames(needed) <- NULL

saveRDS(list(results = results, needed = needed,
             minutes = c(simulation = minutes_sim, forests = minutes_fit),
             settings = list(n_ref = n_ref, n_test = n_test, ntree = ntree, visits = visits)),
        output)
if (nzchar(Sys.getenv("TABLE"))) saveRDS(table, Sys.getenv("TABLE"))
print(overall, digits = 3, row.names = FALSE)
print(needed, row.names = FALSE)
print(results[results$detection != "all", ], digits = 3, row.names = FALSE)
cat("simulation", round(minutes_sim, 1), "min; forests", round(minutes_fit, 1), "min\n")

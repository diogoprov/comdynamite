# Package A, question 7: amendment 4 of dev/criterios-comparacao-empirica.md. Plastic communities
# whose species differ in plasticity, given to the classifiers trained with one plasticity for
# all, and the verdict from the trait alone. Simulations only.
#
#   DATA=brans CORES=16 Rscript data-raw/mono_empirical_stress.R
#
# Writes data-raw/mono_empirical_stress_<data>.rds.
n_stress <- as.integer(Sys.getenv("N_STRESS", "500"))
part <- function(file, until) {
  s <- readLines(file)
  parse(text = s[seq_len(grep(until, s)[1] - 1)])
}
# settings, priors and sampling of the main run, without its jobs
eval(part("data-raw/mono_empirical_run.R", "^one <- function"))
main_dir <- jobs_dir
stress_dir <- paste0(main_dir, "_stress")
dir.create(stress_dir, recursive = TRUE, showWarnings = FALSE)
seed_stress <- c(brans = 8e6, tundra = 9e6)[[data_set]]

one_varied <- function(i) {
  file <- file.path(stress_dir, sprintf("job_%05d.rds", i))
  if (file.exists(file)) return("skipped")
  tryCatch({
    seed <- seed_stress + i
    set.seed(seed)
    par <- draw("plastic")
    n_sp <<- as.integer(par$pool)
    b <- stats::runif(n_sp, 0, min(2 * par$plasticity, 1))
    com <- list(n = design$sites, optimum = (seq_len(n_sp) - stats::runif(n_sp)) / n_sp * 100,
                env = 50 + (stats::runif(design$sites) - 0.5) * par$width,
                founder = sample(n_sp, design$sites, replace = TRUE))
    land <- landscape_implicit(com$n)
    land$env <- com$env
    sim <- run_mono(com, land, 0, par$dispersal, seed + 1e9, sigma = par$sigma,
                    inter = par$inter, plasticity = b)
    # sample_community() adds the plastic part from par: here one column per species
    sim$evolution$genetic <- sim$evolution$genetic + outer(com$env - mean(com$env), b)
    par$plasticity <- 0
    set.seed(seed + 5e8)
    field <- sample_community(sim, com$env, par)
    save_job(data.frame(job = i, model = "plastic_varied", mean_b = mean(b),
                        t(empirical_stats(field$y, field$z, field$x))), file)
    "done"
  }, error = function(e) paste("ERROR job", i, conditionMessage(e)))
}
stamp("start stress", data_set, n_stress, "communities,", cores, "cores")
status <- unlist(parallel::mclapply(seq_len(n_stress), one_varied, mc.cores = cores,
                                    mc.preschedule = FALSE))
print(table(sub("^(ERROR).*", "\\1", status)))
if (any(grepl("^ERROR", status))) {
  print(utils::head(grep("^ERROR", status, value = TRUE), 3))
  quit(status = 1)
}
varied <- do.call(rbind, lapply(list.files(stress_dir, "^job_.*rds$", full.names = TRUE),
                                readRDS))

# The classifiers of mono_empirical_power.R, trained again with the same seeds ----
eval(part("data-raw/mono_empirical_power.R", "^# P1 ----"))
fit <- fit_both(v)
fit_trait <- fit_both(stat_groups$trait)$pair
numbers <- function(d) {
  data.frame(p_all = p_all(fit$all, d),
             p_pair = stats::predict(fit$pair, d)$predictions[, "E"],
             p_trait = stats::predict(fit_trait, d)$predictions[, "E"])
}
rates <- function(d, model) {
  n <- numbers(d)
  yes <- n$p_all >= 0.9 & n$p_pair >= 0.9
  data.frame(model = model, n = nrow(d), evolution = mean(yes),
             evolution_with_trait = mean(yes & n$p_trait > 0.5),
             open = mean(n$p_all >= 0.9 & n$p_pair > 0.1 & !(yes & n$p_trait > 0.5)),
             plasticity = mean(n$p_pair <= 0.1 & n$p_all < 0.9), mean_p_pair = mean(n$p_pair))
}
out <- do.call(rbind, c(lapply(sort(unique(te$model)), function(k) rates(te[te$model == k, ], k)),
                        list(rates(varied, "plastic_varied"))))
cat("\nVerdicts by true model (test simulations, and the new plastic communities)\n")
print(out, digits = 3, row.names = FALSE)
bad <- out$evolution[out$model == "plastic_varied"]
cat("Amendment 4:", if (bad <= 0.05) "PASS" else "TRAIN AGAIN", "\n")
cat("AUC of evolution against the varied plastic communities:",
    round(auc(c(numbers(te[te$evolves, ])$p_pair, numbers(varied)$p_pair),
              rep(c(TRUE, FALSE), c(sum(te$evolves), nrow(varied)))), 3), "\n")
print(round(rbind(plastic = colMeans(te[te$model == "plastic", v]),
                  plastic_varied = colMeans(varied[v]),
                  evolution = colMeans(te[te$model == "evolution", v])), 2))
saveRDS(list(verdicts = out, n = n_stress),
        sprintf("data-raw/mono_empirical_stress_%s.rds", data_set))

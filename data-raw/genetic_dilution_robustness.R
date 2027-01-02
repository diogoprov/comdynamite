# Genetic dilution: the sign map under other strengths of selection and other growth.
# Criteria: dev/criterios-diluicao-robustez.md. All data are simulated.
#
#   Rscript data-raw/genetic_dilution_robustness.R        TEST=1 for 2 replicates; CORES, JOBS
#
# Same individual-based engine and settings as genetic_dilution_map.R, read from that script; only
# sigma2 and d change. Writes one file per setting in JOBS; a finished setting is not run again.
# genetic_dilution_robustness_analysis.R reads them.

# Settings ----
test <- Sys.getenv("TEST", "0") == "1"
lines <- readLines("data-raw/genetic_dilution_map.R")
Sys.setenv(JOBS = Sys.getenv("JOBS", "data-raw/mono_jobs"))
eval(parse(text = lines[seq_len(grep("^# Run ----", lines) - 1)]))
jobs_dir <- file.path(Sys.getenv("JOBS"), if (test) "robustness_test" else "robustness")
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)
reps <- if (test) 2 else 48
seed0 <- 20e6 + if (test) 5e6 else 0
settings <- data.frame(sigma2 = c(50, 50, 100, 200, 200), d = c(0.1, 0.5, 0.5, 0.1, 0.5))
# `flows` stays as in the map: numbers of immigrants, the same whatever the emigration

# Run ----
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"),
                           ..., "\n")
plan <- merge(expand.grid(rep = seq_len(reps), species = species, flow = flows, dist = dists),
              forms[forms$form %in% c("none", "gaussian", "peaked"), ])
for (s in seq_len(nrow(settings))) {
  file <- file.path(jobs_dir, paste0("setting_", s, ".rds"))
  if (file.exists(file)) next
  sigma2 <- settings$sigma2[s]   # run_island() reads both from here
  d <- settings$d[s]
  stamp("sigma2", sigma2, "d", d, "start,", nrow(plan), "islands")
  out <- parallel::mclapply(seq_len(nrow(plan)), function(i) {
    with(plan[i, ], run_island(seed0 + (s - 1) * nrow(plan) + i, form, width, height, species,
                               flow, dist))
  }, mc.cores = cores)
  stopifnot(vapply(out, is.numeric, NA))
  runs <- cbind(sigma2 = sigma2, d = d, plan, do.call(rbind, out))
  saveRDS(runs, paste0(file, ".part"))
  file.rename(paste0(file, ".part"), file)
  stamp("end,", sum(is.na(runs$lag)), "islands without a lag")
}

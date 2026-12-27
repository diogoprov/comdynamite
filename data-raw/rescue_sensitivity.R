# Sensitivity of the partition of question 27 (dev/plano-pergunta-27.md, section 7, first risk)
# to what switching a mechanism off means. Two alternatives to the definitions of phase 2, one
# at a time:
#
#   no_variance  adaptation = FALSE also takes G out of P (no load), instead of freezing the
#                means and keeping G in P;
#   stay         individuals that would reach a closed cell stay home, instead of dying on the
#                way.
#
# They run on 90 of the 360 cells of phase 2 (gradual change, inter 0.5: every topology,
# dispersal, G and pool), with the same seed, so the factual worlds and the counterfactuals
# that the alternative does not touch are those of phase 2.
# data-raw/rescue_sensitivity_analysis.R compares them with phase 2 on the same cells.
#
# Run from the root of the package. CORES, N_REP, VARIANTS (comma separated), CELLS (a subset,
# for a test), CELL_DIR and OUTPUT change it; cells already saved are skipped, so an
# interrupted run resumes.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
source("data-raw/rescue_scenario.R")
cores <- as.integer(Sys.getenv("CORES", "6"))
n_rep <- as.integer(Sys.getenv("N_REP", "40"))
variants <- strsplit(Sys.getenv("VARIANTS", "no_variance,stay"), ",")[[1]]
cell_dir <- Sys.getenv("CELL_DIR", "data-raw/rescue_sensitivity_cells")
output <- Sys.getenv("OUTPUT", "data-raw/rescue_sensitivity.rds")
SEED <- 2027
VARIANTS <- list(no_variance = list(without_adaptation = "no_variance", blocked = "die"),
                 stay = list(without_adaptation = "freeze", blocked = "stay"))
stopifnot(all(variants %in% names(VARIANTS)))

# the design of phase 2 (data-raw/rescue_factorial.R), so the cells keep their numbers
design <- expand.grid(topology = c("grid", "points", "river"),
                      dispersal = c(0.001, 0.005, 0.02, 0.1, 0.3),
                      genetic_var = c(2, 10), change = c("gradual", "abrupt"),
                      n_species = c(5, 15, 30), inter = c(0.5, 1),
                      stringsAsFactors = FALSE)
design$cell <- seq_len(nrow(design))
cells <- design$cell[design$change == "gradual" & design$inter == 0.5]
cells_arg <- Sys.getenv("CELLS", "")
if (nzchar(cells_arg)) cells <- intersect(cells, eval(parse(text = cells_arg)))
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cell_file <- function(variant, i) file.path(cell_dir, sprintf("%s_cell_%03d.rds", variant, i))

future::plan(future::multicore, workers = cores)
started <- Sys.time()
for (variant in variants) {
  how <- VARIANTS[[variant]]
  for (i in cells) {
    if (file.exists(cell_file(variant, i))) next
    d <- design[i, ]
    t0 <- Sys.time()
    rp <- suppressWarnings(rescue_partition(
      scenario(d$topology, d$dispersal, d$genetic_var, d$change, d$n_species, d$inter),
      step = T0, horizon = HORIZON, n_rep = n_rep, outcome = OUTCOMES, seed = SEED, n_boot = 0,
      without_adaptation = how$without_adaptation, blocked = how$blocked))
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    saveRDS(list(cell = d, variant = variant, values = rp$replicates, n_rep = n_rep,
                 seconds = secs), cell_file(variant, i))
    cat(sprintf("%s, cell %3d (%s, dispersal %g, G %g, %d species): %.0f s\n", variant, i,
                d$topology, d$dispersal, d$genetic_var, d$n_species, secs))
  }
}
future::plan(future::sequential)
hours <- as.numeric(difftime(Sys.time(), started, units = "hours"))

files <- unlist(lapply(names(VARIANTS), function(v) cell_file(v, cells)))
files <- files[file.exists(files)]
values <- do.call(rbind, lapply(files, function(f) {
  x <- readRDS(f)
  cbind(variant = x$variant, x$cell[rep(1, nrow(x$values)), ], x$values, row.names = NULL)
}))
done <- table(values$variant[!duplicated(paste(values$variant, values$cell))])
saveRDS(list(design = design, cells = cells, values = values, done = done,
             variants = VARIANTS[names(done)],
             settings = list(n_rep = n_rep, seed = SEED, cores = cores),
             hours = hours, session = utils::sessionInfo()),
        output)
print(done)
cat("Saved to", output, "\n")

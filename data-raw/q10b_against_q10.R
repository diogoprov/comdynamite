# Validation of data-raw/q10b_run.R: the communities of question 10 (its seeds) again, with
# omega = Inf. The IGR must agree within 0.01 (question 10 leaves the first step of each block
# out). Needs the files of question 10 in Q10_JOBS. Run from the package root.
Sys.setenv(STAGE = "1")
script_b <- readLines("data-raw/q10b_run.R")
eval(parse(text = script_b[seq_len(max(grep("^# Run ----", script_b)) - 1)]))
q10_jobs <- Sys.getenv("Q10_JOBS", "data-raw/q10_jobs")
old_cells <- expand.grid(dispersal = c(0.001, 0.01, 0.1), landscape = c("implicit", "grid"),
                         environment = c("constant", "fluctuating"),
                         r_max = c("equal", "uneven"), inter = c(1, 0.5),
                         stringsAsFactors = FALSE)
one <- function(id) {
  cell <- old_cells[id, ]
  old <- readRDS(sprintf("%s/job_%05d.rds", q10_jobs, id))$invasions
  stopifnot(old$cell[1] == id, old$rep[1] == 1)
  set.seed(10e6 + id)  # the seed of question 10
  com <- make_community(cell)
  runs <- expand.grid(species = 1:6, setting = c(1, 5, 6))  # omega Inf; h2 0, 0.1, 0.5
  do.call(rbind, Map(function(i, k) {
    s <- settings[k, ]
    v <- invade_b(com, cell, i, s)
    v <- v[v$kind != "adapted", ]
    h_inv <- ifelse(v$kind == "own", s$h2, 0)
    was <- old[old$species == i & old$h_res == s$h2, ]
    data.frame(id = id, environment = cell$environment, h2 = s$h2, species = i, h_inv = h_inv,
               new = v$igr, old = was$igr[match(h_inv, was$h_inv)])
  }, runs$species, runs$setting))
}
r <- do.call(rbind, parallel::mclapply(c(1, 2, 3, 7, 8, 9, 14, 26, 33, 39), one,
                                       mc.cores = 10))
r$difference <- abs(r$new - r$old)
print(stats::aggregate(difference ~ environment + h2, r, max))
cat(nrow(r), "growth rates, correlation", stats::cor(r$new, r$old), " NA",
    sum(is.na(r$difference)), "\n")
cat(if (max(r$difference) < 0.01) "PASS" else "FAIL", "\n")

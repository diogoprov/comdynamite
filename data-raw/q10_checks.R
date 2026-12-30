# Checks of question 10 made after its results were seen (post hoc); no criterion depends on
# them. (1) The means and the share of communities in which S, I and M fall, recomputed from
# the measures of each community. (2) Whether the invasion growth rate depends on the time the
# invader has to adapt: 200 steps, as in the study, against 1200, in 18 new communities.
# Input: data-raw/q10_coexistence_evolution.rds and the functions of
# data-raw/q10_coexistence_evolution.R. Run from the package root; about 20 s on 9 cores.

# Settings ----
cores <- 9
cells_checked <- c(1:6, 13:15, 25:30, 37:39)
settle <- c(4, 24)  # blocks of 50 steps before the measurement
seed_check <- 100   # plus the cell

# Communities in which the measures fall ----
out <- readRDS("data-raw/q10_coexistence_evolution.rds")
own <- out$measures[out$measures$h_res == out$measures$h_inv, ]
own <- merge(own, out$cells, by = "cell", suffixes = c("", "_cell"))
cat("means by competition and heritability\n")
print(stats::aggregate(cbind(S, I, M, all_invade) ~ h_res + inter, own, mean), digits = 3)
none <- own[own$h_res == 0, c("cell", "rep", "S", "I", "M")]
pairs <- merge(own[own$h_res > 0, ], none, by = c("cell", "rep"), suffixes = c("", "_none"))
pairs <- transform(pairs, S_falls = S < S_none, I_falls = I < I_none, M_falls = M < M_none)
cat("\nshare of communities in which each measure falls\n")
print(stats::aggregate(cbind(S_falls, I_falls, M_falls) ~ h_res + inter, pairs, mean),
      digits = 3)

# Time for the invader to adapt ----
Sys.setenv(JOBS = file.path(tempdir(), "q10_checks"))
script <- readLines("data-raw/q10_coexistence_evolution.R")
eval(parse(text = script[seq_len(grep("^# Run ----", script) - 1)]))
one_check <- function(cl) {
  rate <- lapply(settle, function(s) {
    blocks_settle <<- s
    set.seed(seed_check + cl)
    com <- make_community(cells[cl, ])
    stopifnot(ncol(com$env_time) >= n_resident + (s + blocks_window) * n_block)
    do.call(rbind, lapply(h2_levels, function(h) invade(com, cells[cl, ], 1, h)))
  })
  data.frame(cell = cl, rate[[1]][c("h_res", "h_inv")], short = rate[[1]]$igr,
             long = rate[[2]]$igr)
}
checks <- parallel::mclapply(cells_checked, one_check, mc.cores = cores)
stopifnot(!vapply(checks, inherits, logical(1), "try-error"))
checks <- do.call(rbind, checks)
checks$change <- abs(checks$long - checks$short)
cat("\ninvasion growth rate after 200 and 1200 steps of adaptation\n")
print(stats::aggregate(cbind(short, long) ~ h_res + h_inv, checks, mean), digits = 3)
cat("largest change:", format(max(checks$change), digits = 2), "in", length(cells_checked),
    "communities\n")

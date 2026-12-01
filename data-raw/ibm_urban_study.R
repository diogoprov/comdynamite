# Block L: the model of Urban & De Meester (2009, Proc R Soc B 276: 4129-4138,
# doi:10.1098/rspb.2009.1382) run with the individual-based engine, simulate_individuals().
#
# Why. The replication with the population engine (data-raw/replication_urban2009.R, article
# replication-urban) reproduced the dominance of an evolving species over a non-evolving one
# and the U-shaped distribution of abundances, but not the strong order-of-arrival effect with
# both species evolving, the monopolization region of their Fig. 4, or the loss of the source
# at high dispersal (their Fig. 3). In full sites the realised immigration of that translation
# matches theirs (about 25 immigrant recruits per destination and generation at m = 0.05), so
# the dispersal error found in the replication of Leibold et al. (2019) is not repeated here.
# In the vacant site, however, their offspring pool r sum_k N_k P_kj fills empty microsites up
# to its size, so a source sends about r (m / 2) N = 12.5 recruits per time step, 125 per
# generation of 10 steps, against 25 per generation in the Beverton-Holt translation and about
# 1250 with the lottery of data-raw/mechanisms_urban2009.R (Poisson fecundity 5 per step). The
# individual-based engine runs their demography directly: survival (1 - b) f each step,
# r = 0.5 offspring per adult and step, empty microsites filled up to the size of the pool,
# haploid clonal loci.
#
# Translation (x 100 scale; data-raw/ibm_urban.R, run_urban_ibm()): three sites of 1000
# microsites with environment 40, 40 and 60 and microsite SD 2.5; m to each other site in
# equal halves; survival (1 - 0.1) exp(-((z - e) / 50)^2) (omega = 0.5 x 100 in their
# notation); r = 0.5; capacity Inf (no logistic term); phenotypic noise SD 2.5; 20 haploid
# loci as 10 diploid loci copied clonally, effect 5 per allele (their phenotype, the mean of
# 20 alleles, x 100), mutation 1e-4 per allele; mutation scenarios start without variance at
# phenotype 40; standing variation draws each allele as 1 with probability 0.4; a species that
# does not evolve has no loci and phenotype 40 plus noise. Species 1 fills site 1 and
# species 2 site 2 with 1000 individuals each; the vacant site opens to species 2 at step 201
# and to species 1 at step 201 - delay (delay > 0: species 1 first); until then offspring
# bound there stay home.
#
# Design, fixed before running (seeds by setting and replicate):
# * D-A (their Fig. 2): genetic in none, mutation_sp1, mutation_both, standing_sp1,
#   standing_both; delay in -50, -20, -10, -5, 0, 5, 10, 20, 50 steps; m = 0.05 for both;
#   5200 steps (5000 after the opening); 50 runs per cell. Response: final abundances of each
#   species in the new site.
# * D-B (their Fig. 4): mutation_both, delay 0, dispersal of each species on the grid of
#   data-raw/replication_urban2009.R (11 values from 0.005 to 0.5, log scale); 5200 steps;
#   20 runs per cell. Response: (N1 - N2) / 1000 in the new site, and the dominance of the
#   better disperser, (N_better - N_poorer) / 1000, off the diagonal.
# * D-C (their Fig. 3): mutation_both, delay 0, m in 0.01, 0.05 and 0.10 for both; 20,200
#   steps, records every 500; 40 runs. Response: share of the winner of the new site (the
#   species with more individuals there at the end) among the individuals of its own source
#   site.
# * Checks, reported and not tested, from the demography sums of D-A (none, delay 0; records
#   at steps 200, 210 and 5200): immigrant recruits per source and generation (10 steps)
#   before the opening = immigrants of steps 1 to 200 / 2 / 20, expected about 25.6 at
#   m = 0.05; immigrant recruits into the new site in its first 10 steps = immigrants of
#   steps 201 to 210 minus 10 x the rate per step before the opening, expected about 250
#   (125 from each source).
#
# Hypotheses, from the results of their paper (thresholds are ours, since their figures give
# no numbers we could read):
# * H-U1 (an evolving species beats a non-evolving one even when it arrives second, Fig. 2b):
#   in mutation_sp1 at delay -50, species 1 holds more than half of the new site (mean of the
#   share N1 / (N1 + N2) over the runs with individuals there).
# * H-U2 (monopolization with mutation, Fig. 2c): in mutation_both, pooling delays +10 and
#   -10 (with the species labels swapped for -10), the first arrival holds at least 75% of the
#   new site on average, and at least 15 percentage points more than in none at the same
#   delays.
# * H-U3 (monopolization with standing variation, Fig. 2e): as H-U2 for standing_both.
# * H-U4 (stronger with standing variation): the share of the first arrival at +-10 is higher
#   in standing_both than in mutation_both.
# * H-U5 (monopolization region of Fig. 4): over the off-diagonal cells in which both rates
#   are 0.05 or lower, the mean dominance of the better disperser is at least 0.25.
# * H-U6 (gene-flow maladaptation region of Fig. 4): over the cells in which the better
#   disperser has 0.2 or more and the poorer 0.05 or less, the mean dominance of the better
#   disperser is below 0.
# * H-U7 (victim of its own success, Fig. 3): at step 20,200, the winner of the new site holds
#   less than half of its own source in more than half of the runs at m = 0.10, and in fewer
#   than half at m = 0.01.
# Interpretation rule: each hypothesis is reported as supported or not; a failure is not
# rescued by changing the thresholds afterwards, and any further analysis is labelled post hoc.
#
# Results (run on 2026-12-01 with the registered settings, 16 cores, 12 min; numbers from
# data-raw/ibm_urban_study.rds, figures from data-raw/figures_ibm_urban.R):
# * Checks: 26.0 immigrant recruits per source and generation (25.6 expected); 232 into the new
#   site in its first 10 steps (about 250 expected from two sources).
# * H-U1 supported: species 1 held 0.972 of the new site in mutation_sp1 at delay -50 (0.97 at
#   every delay, also in standing_sp1).
# * H-U2 not supported: first-arrival share at +-10 was 0.747 in mutation_both, 0.141 above
#   none (0.606); both thresholds missed narrowly.
# * H-U3 supported: 0.778 in standing_both, 0.172 above none.
# * H-U4 supported: standing_both minus mutation_both = 0.031.
# * H-U5 supported: mean dominance of the better disperser 0.39 with both rates <= 0.05.
# * H-U6 supported: -0.33 with the better disperser >= 0.2 and the poorer <= 0.05.
# * H-U7 not supported: the winner held less than half of its own source in 0.60, 0.45 and
#   0.475 of the runs at m = 0.01, 0.05 and 0.10.
# Descriptive: with a lead of 20 steps or more the first arrival held 0.87-0.98 of the new site
# in mutation_both and standing_both, against 0.51-0.61 in none.
# Post hoc reading (not tested): both sources were mixed close to half and half by step 2000 at
# every rate, which seems to be ecological drift between equivalent species in the sources
# rather than gene flow from the new site; the none share at +-10 (0.606) is above that at
# +-20 (0.51), within the noise of 50 nearly all-or-nothing runs.

source("data-raw/ibm_urban.R")

cores <- as.integer(Sys.getenv("CORES", max(1, parallel::detectCores() - 2)))
reps_a <- as.integer(Sys.getenv("REPS_A", 50))
reps_b <- as.integer(Sys.getenv("REPS_B", 20))
reps_c <- as.integer(Sys.getenv("REPS_C", 40))
open_step <- 200
steps_ab <- open_step + 5000
steps_c <- open_step + 20000
genetics <- c("none", "mutation_sp1", "mutation_both", "standing_sp1", "standing_both")
delays <- c(-50, -20, -10, -5, 0, 5, 10, 20, 50)
m_grid <- signif(exp(seq(log(0.005), log(0.5), length.out = 11)), 3)
registered <- reps_a == 50 && reps_b == 20 && reps_c == 40

run_all <- function(design, f) {
  out <- parallel::mclapply(seq_len(nrow(design)), function(i) f(design[i, ]),
                            mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(out, inherits, logical(1), "try-error")
  if (any(bad)) stop("runs failed: ", out[[which(bad)[1]]])
  do.call(rbind, out)
}

# timing: one run of the costliest setting before the main runs
t0 <- Sys.time()
invisible(run_urban_ibm("standing_both", 0, 0.05, seed = 1, n_steps = 1000, record_steps = 1000))
per_step <- as.numeric(difftime(Sys.time(), t0, units = "secs")) / 1000
total_steps <- length(genetics) * length(delays) * reps_a * steps_ab +
  length(m_grid)^2 * reps_b * steps_ab + 3 * reps_c * steps_c
message(sprintf("%.5f s per step; projected %.1f h on %d cores", per_step,
                per_step * total_steps / cores / 3600, cores))
if (per_step * total_steps / cores > 4 * 3600) stop("projection above 4 h")

t0 <- Sys.time()
# D-A
d_a <- expand.grid(genetic = genetics, delay = delays, rep = seq_len(reps_a),
                   stringsAsFactors = FALSE)
res_a <- run_all(d_a, function(d) {
  seed <- 100000 * match(d$genetic, genetics) + 1000 * match(d$delay, delays) + d$rep
  sim <- run_urban_ibm(d$genetic, d$delay, 0.05, seed = seed, n_steps = steps_ab,
                       record_steps = c(open_step, open_step + 10, steps_ab))
  fl <- sim$demography
  data.frame(d, n1 = sim$abundance[3, 1], n2 = sim$abundance[3, 2],
             imm_pre = fl[1, "immigrants"], imm_open = fl[2, "immigrants"])
})
message("D-A: ", format(Sys.time() - t0))
# D-B
d_b <- expand.grid(m1 = m_grid, m2 = m_grid, rep = seq_len(reps_b))
res_b <- run_all(d_b, function(d) {
  seed <- 2e6 + 10000 * match(d$m1, m_grid) + 100 * match(d$m2, m_grid) + d$rep
  sim <- run_urban_ibm("mutation_both", 0, c(d$m1, d$m2), seed = seed, n_steps = steps_ab,
                       record_steps = steps_ab)
  data.frame(d, n1 = sim$abundance[3, 1], n2 = sim$abundance[3, 2])
})
message("D-B: ", format(Sys.time() - t0))
# D-C
d_c <- expand.grid(m = c(0.01, 0.05, 0.10), rep = seq_len(reps_c))
res_c <- run_all(d_c, function(d) {
  seed <- 3e6 + 1000 * match(d$m, c(0.01, 0.05, 0.10)) + d$rep
  rec <- c(seq(500, 20000, 500), steps_c)
  sim <- run_urban_ibm("mutation_both", 0, d$m, seed = seed, n_steps = steps_c,
                       record_steps = rec)
  h <- sim$history
  do.call(rbind, lapply(seq_len(dim(h)[3]), function(s) {
    data.frame(d, step = rec[s], new1 = h[3, 1, s], new2 = h[3, 2, s],
               src1_sp1 = h[1, 1, s], src1_sp2 = h[1, 2, s],
               src2_sp1 = h[2, 1, s], src2_sp2 = h[2, 2, s])
  }))
})
message("D-C: ", format(Sys.time() - t0))

# hypotheses
share_first <- function(tab, genetic, lead) {
  a <- tab[tab$genetic == genetic & tab$delay == lead & tab$n1 + tab$n2 > 0, ]
  b <- tab[tab$genetic == genetic & tab$delay == -lead & tab$n1 + tab$n2 > 0, ]
  mean(c(a$n1 / (a$n1 + a$n2), b$n2 / (b$n1 + b$n2)))
}
a <- res_a[res_a$genetic == "mutation_sp1" & res_a$delay == -50 & res_a$n1 + res_a$n2 > 0, ]
h_u1 <- mean(a$n1 / (a$n1 + a$n2))
first <- vapply(genetics, share_first, numeric(1), tab = res_a, lead = 10)
off <- res_b[res_b$m1 != res_b$m2, ]
better <- ifelse(off$m1 > off$m2, off$n1 - off$n2, off$n2 - off$n1) / 1000
hi <- pmax(off$m1, off$m2)
lo <- pmin(off$m1, off$m2)
h_u5 <- mean(better[hi <= 0.05])
h_u6 <- mean(better[hi >= 0.2 & lo <= 0.05])
last <- res_c[res_c$step == steps_c, ]
win1 <- last$new1 >= last$new2
own <- ifelse(win1, last$src1_sp1 / (last$src1_sp1 + last$src1_sp2),
              last$src2_sp2 / (last$src2_sp1 + last$src2_sp2))
lost <- tapply(own < 0.5, last$m, mean)
pre <- res_a[res_a$genetic == "none" & res_a$delay == 0, ]
checks <- c(imm_source_per_gen = mean(pre$imm_pre) / 2 / (open_step / 10),
            imm_new_first10 = mean(pre$imm_open - 10 * pre$imm_pre / open_step))
hyp <- data.frame(
  hypothesis = paste0("H-U", 1:7),
  value = c(h_u1, first["mutation_both"], first["standing_both"],
            first["standing_both"] - first["mutation_both"], h_u5, h_u6,
            lost[["0.1"]]),
  supported = c(h_u1 > 0.5,
                first["mutation_both"] >= 0.75 && first["mutation_both"] - first["none"] >= 0.15,
                first["standing_both"] >= 0.75 && first["standing_both"] - first["none"] >= 0.15,
                first["standing_both"] > first["mutation_both"],
                h_u5 >= 0.25, h_u6 < 0, lost[["0.1"]] > 0.5 && lost[["0.01"]] < 0.5))
print(first)
print(lost)
print(checks)
print(hyp)
out <- list(fig2 = res_a, fig4 = res_b, fig3 = res_c, m_grid = m_grid, first = first,
            lost = lost, checks = checks, hypotheses = hyp, per_step = per_step)
saveRDS(out, if (registered) "data-raw/ibm_urban_study.rds" else
  file.path(tempdir(), "ibm_urban_study.rds"))

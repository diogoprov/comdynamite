# Package A, monopolization: V1 of dev/plano-pacote-monopolizacao.md. Does the index predict real
# invasions? The end of a run is the start of another, with the same dispersal and evolution, in
# which 20 individuals of an extra species, a copy of the best species of a site with its original
# optimum, take the place of 20 residents of that site only (the extra species has no other habitat,
# so its emigrants are lost). V1 holds if the sign of the predicted and of the simulated growth
# agree in at least 90% of the sites, among those where the index is used (best species below 1%)
# and the predicted growth is not within 0.005 of zero.
#
# Two attempts failed before (2026-12-30), and both led to changes made before any run of the study:
# (1) the invaders were added to the residents, which raised the density by 5%, and 20 replicates
#     left a sampling error three times the threshold (agreement 0.81 to 0.99): test corrected;
# (2) without dispersal in the test, agreement was 0.88 to 1.00 and all the errors had the same
#     sign: the index ignored the invaders that emigrate. INDEX CORRECTED, with the factor
#     (1 - d), and the test now keeps the dispersal.
# V2 to V4 are read from the runs, in mono_analysis.R.
source("data-raw/mono_engine.R")
cores <- as.integer(Sys.getenv("CORES", "16"))
n_com <- as.integer(Sys.getenv("REPS", "6"))
n_inv <- 20L
n_rep <- 200L
n_follow <- 10L
max_sites <- 8L       # sites tested per community, drawn at random

invade <- function(seed_com, h2, germination, dispersal) {
  com <- make_community(seed_com)
  land <- make_landscape(com)
  s <- if (germination < 1) 0.9 else 1
  sim <- run_mono(com, land, h2, dispersal, seed_com * 3, germination = germination,
                  survival = s)
  x <- site_index(sim, dispersal, germination = germination, survival = s)
  use <- which(!is.na(x$share_b) & x$share_b < share_rare & abs(x$igr) > igr_min &
                 x$size > 2 * n_inv)
  if (length(use) == 0) return(NULL)
  set.seed(seed_com * 7)
  use <- use[sample.int(length(use), min(length(use), max_sites))]
  # with a bank, active and dormant individuals pool at the start of the next step
  start0 <- sim$abundance
  z <- sim$evolution$genetic
  if (!is.null(sim$bank)) {
    zb <- sim$evolution$bank_genetic
    start0 <- start0 + sim$bank
    z <- ifelse(is.na(z), zb, ifelse(is.na(zb), z,
                                     (z * sim$abundance + zb * sim$bank) / start0))
  }
  sp <- c(colnames(start0), "invader")
  alpha <- matrix(alpha_intra, n_sp + 1, n_sp + 1, dimnames = list(sp, sp))
  growth <- vapply(use, function(i) {
    start <- cbind(start0, 0L)
    colnames(start) <- sp
    out <- tabulate(sample(rep(seq_len(n_sp), start0[i, ]), n_inv), n_sp)
    start[i, ] <- c(start0[i, ] - out, n_inv)
    opt <- c(com$optimum, com$optimum[x$best[i]])
    traits <- data.frame(optimum = opt, sigma = 10, r_max = r_max, row.names = sp)
    zi <- cbind(z, NA)
    dimnames(zi) <- dimnames(start)
    zi[start == 0] <- NA
    pool <- matrix(TRUE, com$n, n_sp + 1, dimnames = dimnames(start))
    pool[-i, n_sp + 1] <- FALSE
    end <- vapply(seq_len(n_rep), function(r) {
      set.seed(seed_com * 100 + i * 1000 + r)
      out <- simulate_metacommunity(
        land, traits, alpha, dispersal = dispersal, n_steps = n_follow,
        seed_steps = numeric(0), seed_mean = 0, initial = start, pool = pool,
        immigration = "multinomial",
        dormancy = if (germination < 1) dormancy_control(germination, s),
        evolution = evolution_control(genetic_var = c(rep(h2 * var_p, n_sp), 0),
                                      env_var = c(rep((1 - h2) * var_p, n_sp), var_p),
                                      founder = FALSE, initial_mean = if (h2 > 0) zi))
      out$abundance[i, n_sp + 1] + if (is.null(out$bank)) 0 else out$bank[i, n_sp + 1]
    }, 1)
    log(mean(end) / n_inv) / n_follow
  }, 1)
  data.frame(community = seed_com, h2, germination, dispersal, x[use, ], sim = growth)
}

grid <- rbind(expand.grid(seed = 6e6 + seq_len(n_com), h2 = c(0, 0.1, 0.5),
                          germination = 1, dispersal = c(0.001, 0.01, 0.1)),
              expand.grid(seed = 6e6 + seq_len(n_com), h2 = c(0, 0.1, 0.5),
                          germination = c(0.5, 0.2), dispersal = 0.01))
res <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
  tryCatch(invade(grid$seed[i], grid$h2[i], grid$germination[i], grid$dispersal[i]),
           error = function(e) conditionMessage(e))
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, is.character, NA)
if (any(bad)) stop(unique(unlist(res[bad]))[1])
res <- do.call(rbind, res)
res$agree <- sign(res$igr) == sign(res$sim)
v1 <- do.call(rbind, lapply(split(res, list(res$dispersal, res$germination), drop = TRUE),
                            function(d) {
  data.frame(dispersal = d$dispersal[1], germination = d$germination[1], sites = nrow(d),
             agree = mean(d$agree), bias = mean(pmax(d$sim, -1) - pmax(d$igr, -1)),
             cor = stats::cor(pmax(d$igr, -1), pmax(d$sim, -1)))
}))
print(v1, digits = 3, row.names = FALSE)
cat("agreement over all:", round(mean(res$agree), 3), "\n")
cat("V1:", if (all(v1$agree >= 0.9)) "PASS" else "FAIL", "\n")
saveRDS(list(v1 = v1, sites = res), "data-raw/mono_validity.rds")

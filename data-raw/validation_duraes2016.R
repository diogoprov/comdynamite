# Can simulate_individuals() reproduce the stream-insect metacommunity model of Duraes et al.
# (2016)? All data are simulated. The model was also used by Valente-Neto et al. (2017) with
# an observed network; their data are not used here.
#
# The model of Duraes et al. (2016), per step: adults disperse along the channel, each lays
# N = 10 offspring and dies, the offspring drift along the channel, the J = 100 microsites of a
# patch are filled by a lottery weighted by lambda_si n_si (Gaussian fitness times the number
# of offspring of the species that arrived), and each recruit then survives with probability
# lambda_si (1 - K). Here: selection = "fecundity", inheritance = "clonal", genetic_var = 0,
# recruitment = "soft_viability", fecundity_draw = "fixed" with r_max = 10, recruit_survival = TRUE,
# recruit_mortality = K, microsites = 100, and stage_kernels for adults and offspring.
#
# Interpretation of their kernels, declared. The equations and Table 1 of Duraes et al. (2016)
# disagree in the signs and directions of the constants, and leave open whether the constant
# kappa normalises the kernel. We read the constants as rates of an exponential (Laplace)
# kernel of the distance travelled downstream and upstream along the channel, with rows
# normalised so that every individual lands somewhere (staying included): offspring
# exp(-d_down / 1 - d_up / 0.25); adults with weak dispersal exp(-d_down / 0.25 - d_up / 1);
# adults with strong dispersal exp(-d_down / 10000 - d_up / 2500), nearly flat. Distances in
# units of the mean reach length.
#
# Their network (30 nodes) is hypothetical and shown only in a figure, so the replication is
# qualitative: a network of 30 sites from river_network(), with an environment v in [0, 1]
# that rises from the headwaters (0) to the outlet (1) with larger variance at confluences
# (Benda et al. 2004, as in their Fig. 1): v = 1 - distance from outlet / maximum, plus normal
# noise with sd 0.05 (0.15 at confluences), truncated to [0, 1]. Connectivity is closeness
# centrality, 1 / sum of channel distances to the other sites. Ten species; the start is a
# random multinomial of 100 adults per site (zero-sum). Ten steps, 200 replicates per
# scenario (theirs 1000). Six scenarios, as theirs: dispersal assembly (omega = 1000,
# K = 0.8), niche assembly with optima uniform on [0, 1] (whole gradient) and on [0, 0.3]
# (headwaters), omega = 0.3 and K = 0; each with weak and strong adult dispersal. Local
# richness at step 10 against closeness (standardised), GLM quasipoisson by scenario.
#
# Criteria, fixed and committed before running anything (2026-12-08):
#   D0. Defaults unchanged: covered by tests/testthat/test-stage-kernels.R (bit-identical runs).
#   D1. Post-recruitment survival: with microsites full after the lottery, the mean number of
#       survivors per site equals the sum over recruits of f (1 - K), within 3 Monte Carlo
#       standard errors, for K = 0, 0.5 and 0.8.
#   D2. Two dispersal stages: with neutral species, the share of offspring of adults from site
#       i that reach each site equals row i of K_adult %*% K_offspring (chi-square test,
#       p > 0.01, for three source sites).
#   D3. Replication of the results of Duraes et al. (2016), Figs. 5 and 6:
#     (a) dispersal assembly, weak dispersal: slope of richness on closeness > 0 (95% CI);
#     (b) dispersal assembly: slope with weak dispersal > slope with strong (CI of the
#         interaction excludes 0);
#     (c) dispersal assembly, strong dispersal: |slope| < 0.25 slope with weak dispersal;
#     (d) niche assembly, whole gradient: slope > 0 for both dispersal levels;
#     (e) niche assembly: slope with headwater optima < slope with whole-gradient optima, for
#         both dispersal levels;
#     (f) mean local richness higher with strong than with weak dispersal in each of the three
#         assembly types.
# Everything is reported, failures included.
#
# Results (run 2026-12-08; criteria unchanged after the run):
#   D1 passed, 9 of 9 (e.g. K = 0.8: 17.53 expected and 17.34 observed survivors, se 0.16).
#   D2 passed, 3 of 3 (p = 0.75, 0.96, 0.47; chisq.test warned of small expected counts in the
#       pooled cell of two source sites).
#   D3, slope of richness on standardised closeness (95% CI) and mean richness at step 10:
#       dispersal assembly, weak         0.115 [0.110, 0.121]    6.56
#       dispersal assembly, strong       0.031 [0.027, 0.035]    7.66
#       niche, whole gradient, weak      0.092 [0.083, 0.100]    4.98
#       niche, whole gradient, strong   -0.001 [-0.006, 0.005]   6.69
#       niche, headwaters, weak         -0.152 [-0.168, -0.136]  4.86
#       niche, headwaters, strong       -0.077 [-0.086, -0.069]  4.67
#     (a) passed. (b) passed, interaction 0.085 [0.078, 0.091]. (c) failed narrowly: 0.031
#     against 0.25 x 0.115 = 0.029. (d) failed: the slope is flat with strong dispersal.
#     (e) passed, interactions -0.244 (weak) and -0.076 (strong). (f) failed in the headwater
#     niche scenario only (4.67 strong against 4.86 weak). Three of six criteria passed.
#   Interpretation, not tested: with strong dispersal adults reach every site, which seems to
#   erase the effect of connectivity also under niche assembly, and it sends the offspring of
#   headwater specialists to unsuitable sites downstream. Criterion (d) asked more than their
#   text supports, since their claim for Fig. 6A does not separate the dispersal levels; it is
#   still reported as a failure. Our network has 5 confluences, and theirs is not available.
#
# Post hoc (2026-12-09), D3 on their network (THEIR_NETWORK = TRUE). The code of the model,
# archived with Valente-Neto et al. (Freshwater Biology, doi 10.1111/fwb.13050, Supporting
# Information S2, no license, read and run from the user's disk and never copied here),
# became available after the run above. It holds their hypothetical 30-node network, the
# environment of its nodes (1.4 at the outlet to 0.1 at the four headwaters), and kernels
# unlike our reading: adults exp(-a d) in both directions with a = 0.01 (high dispersal,
# here "strong") and 0.5 (low, here "weak"), larvae exp(-10 d) downstream and exp(-d)
# elsewhere. data-raw/equivalence_duraes2016.R showed that simulate_individuals() with
# microsite_draw = "with_replacement" reproduces their code (strict R0 passed). D3 is rerun
# with their network, environment and kernels, that draw, and closeness from their
# distances; the criteria (a) to (f) are unchanged. Optima: uniform on the range of their
# environment (whole gradient) or on its lowest 30% (headwaters). Niche breadth 0.3 as in
# the article (Table 1), and 0.7 as in their code, both reported. The first run is not
# replaced.
#
# Results of the post hoc run (2026-12-09; slope [95% CI], mean richness; strong / weak):
#   niche breadth 0.3: (a) passed 0.036 [0.032, 0.041]; (b) passed, interaction 0.023;
#     (c) failed, 0.014 against 0.25 x 0.036 = 0.009; (d) passed, 0.229 and 0.200; (e)
#     passed, interactions -0.348 and -0.268; (f) failed, whole gradient 5.177 / 5.180,
#     headwaters 7.09 / 7.33. Four of six.
#   niche breadth 0.7: (a) passed 0.036; (b) passed, 0.027; (c) passed, 0.008 against 0.009;
#     (d) passed, 0.128 and 0.030; (e) passed, -0.127 and -0.031; (f) failed, whole gradient
#     6.98 / 8.19. Five of six.
#   The failure of (d) on our network seems to come from our reading of the kernels (a
#   nearly flat "strong" kernel); (f) fails with their own network and kernels, so the
#   higher richness with strong dispersal of their Fig. 5 does not hold in every niche
#   scenario of the model as coded (interpretation, not tested). Their larval kernel sends
#   almost no larvae downstream (from node 6: 42% stay, 58% go upstream).
#
# Run from the root of the package: Rscript data-raw/validation_duraes2016.R
# The results are saved in data-raw/validation_duraes2016.rds.

# Settings ----
their_network <- identical(Sys.getenv("THEIR_NETWORK"), "TRUE")
their_file <- Sys.getenv("DURAES_SCRIPT",
                         "~/Downloads/fwb13050-sup-0002-simulation_function.r")
out_file <- if (their_network) "data-raw/validation_duraes2016_theirnet.rds" else
  "data-raw/validation_duraes2016.rds"
seed <- 20161  # one seed for the whole study
n_sites <- 30
n_species <- 10
J <- 100       # microsites per site
N <- 10        # offspring per adult
n_steps <- 10
n_reps <- 200  # replicates per scenario of D3
d1_reps <- 500
d2_reps <- 50

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}

# 1. Network, environment and kernels ----
make_network <- function() {
  net <- river_network(n_sites)
  # sites into which two or more reaches flow are confluences
  n_up <- tabulate(net$downstream[!is.na(net$downstream)], n_sites)
  noise_sd <- ifelse(n_up >= 2, 0.15, 0.05)
  v <- 1 - net$distance / max(net$distance) + stats::rnorm(n_sites, 0, noise_sd)
  v <- pmin(pmax(v, 0), 1)
  land <- landscape_river(net, env = v)
  d_down <- land$downstream
  d_up <- t(d_down)
  kern <- function(scale_down, scale_up) {
    k <- exp(-d_down / scale_down - d_up / scale_up)
    k / rowSums(k)
  }
  dist <- as.matrix(land$dist)
  list(land = land, v = v, confluence = n_up >= 2, env_range = c(0, 1),
       closeness = 1 / rowSums(dist),
       offspring = kern(1, 0.25),
       adult = list(weak = kern(0.25, 1), strong = kern(10000, 2500)))
}

duraes_control <- function(omega, K, microsites = J, survival = TRUE,
                           draw = "without_replacement") {
  individual_control(selection = "fecundity", inheritance = "clonal",
                     microsites = microsites, recruitment = "soft_viability",
                     fecundity_draw = "fixed", recruit_survival = survival,
                     recruit_mortality = K, omega = omega, microsite_draw = draw)
}

# their network, environment and kernels, read from their file at run time (post hoc)
read_their_network <- function() {
  src <- readLines(path.expand(their_file), encoding = "latin1", warn = FALSE)
  e <- new.env()
  stop_at <- grep("^#Larval colonization probability", src) - 1
  kernels <- function(alpha, beta) {
    e$phi.a <- 0.5
    e$alpha.a <- alpha
    e$beta.a <- beta
    i <- grep("^##Dispersal probability between patches", src)
    j <- grep("^##Dispersion function", src) - 1
    eval(parse(text = src[i:j]), envir = e)
    k <- t(e$Pda)  # their column = source; our row = source
    k / rowSums(k)
  }
  suppressWarnings(suppressMessages(eval(parse(text = src[seq_len(stop_at)]), envir = e)))
  np <- e$np
  env <- e$env[seq_len(np)]  # one value more than nodes in their vector; they use 1..np
  adult <- list(weak = kernels(0.5, -0.5), strong = kernels(0.01, -0.01))
  offspring <- t(e$Pdl) / rowSums(t(e$Pdl))
  land <- landscape_matrix(adult$weak, env = env, dist = e$d)
  list(land = land, v = env, confluence = NULL, env_range = range(env),
       closeness = 1 / rowSums(e$d), offspring = offspring, adult = adult)
}

species_names <- paste0("sp", seq_len(n_species))

# 2. D1: survival after recruitment ----
check_d1 <- function(nw) {
  sites <- c(1, 10, 20)
  out <- list()
  for (K in c(0, 0.5, 0.8)) {
    traits <- data.frame(optimum = 0.5, sigma = 0.3, r_max = N, row.names = "sp1")
    init <- matrix(0, n_sites, 1, dimnames = list(rownames(nw$land$env), "sp1"))
    init[sites, 1] <- J
    surv <- replicate(d1_reps, {
      sim <- simulate_individuals(nw$land, traits, init, n_steps = 1,
                                  stage_kernels = list(offspring = diag(n_sites)),
                                  control = duraes_control(0.3, K))
      sim$abundance[sites, 1]
    })
    f <- exp(-(nw$v[sites] - 0.5)^2 / (2 * 0.3^2))
    expected <- J * f * (1 - K)
    se <- apply(surv, 1, stats::sd) / sqrt(d1_reps)
    obs <- rowMeans(surv)
    out[[length(out) + 1]] <- data.frame(K = K, site = sites, expected = expected,
                                         observed = obs, se = se,
                                         pass = abs(obs - expected) <= 3 * pmax(se, 1e-12))
  }
  do.call(rbind, out)
}

# 3. D2: two dispersal stages ----
check_d2 <- function(nw) {
  ka <- nw$adult$weak
  kl <- nw$offspring
  traits <- data.frame(optimum = 0.5, sigma = 1000, r_max = 1, row.names = "sp1")
  big <- 200 * d2_reps
  out <- list()
  for (i in c(1, 10, 25)) {
    init <- matrix(0, n_sites, 1, dimnames = list(rownames(nw$land$env), "sp1"))
    init[i, 1] <- 200
    counts <- rowSums(replicate(d2_reps, {
      sim <- simulate_individuals(nw$land, traits, init, n_steps = 1,
                                  stage_kernels = list(adult = ka, offspring = kl),
                                  control = duraes_control(1000, 0, microsites = 200,
                                                           survival = FALSE))
      sim$abundance[, 1]
    }))
    p <- (ka %*% kl)[i, ]
    # pool destinations with expected counts below 5
    small <- p * sum(counts) < 5
    obs <- c(counts[!small], sum(counts[small]))
    pr <- c(p[!small], sum(p[small]))
    keep <- pr > 0
    test <- stats::chisq.test(obs[keep], p = pr[keep] / sum(pr[keep]))
    out[[length(out) + 1]] <- data.frame(source = i, n = sum(counts), df = test$parameter,
                                         p_value = test$p.value, pass = test$p.value > 0.01)
  }
  do.call(rbind, out)
}

# 4. D3: the six scenarios ----
scenarios <- expand.grid(dispersal = c("weak", "strong"),
                         assembly = c("dispersal", "niche_whole", "niche_headwater"),
                         stringsAsFactors = FALSE)

run_scenario <- function(nw, assembly, dispersal, niche_sigma = 0.3,
                         draw = "without_replacement") {
  omega <- if (assembly == "dispersal") 1000 else niche_sigma
  K <- if (assembly == "dispersal") 0.8 else 0
  lo <- nw$env_range[1]
  upper <- lo + diff(nw$env_range) * (if (assembly == "niche_headwater") 0.3 else 1)
  rows <- vector("list", n_reps)
  for (r in seq_len(n_reps)) {
    traits <- data.frame(optimum = stats::runif(n_species, lo, upper), sigma = omega,
                         r_max = N, row.names = species_names)
    init <- t(stats::rmultinom(n_sites, J, rep(1, n_species)))
    dimnames(init) <- list(rownames(nw$land$env), species_names)
    sim <- simulate_individuals(nw$land, traits, init, n_steps = n_steps,
                                stage_kernels = list(adult = nw$adult[[dispersal]],
                                                     offspring = nw$offspring),
                                control = duraes_control(omega, K, draw = draw))
    rows[[r]] <- data.frame(rep = r, site = seq_len(n_sites),
                            richness = rowSums(sim$abundance > 0),
                            abundance = rowSums(sim$abundance))
  }
  out <- do.call(rbind, rows)
  out$closeness <- nw$closeness[out$site]
  out$cz <- as.numeric(scale(nw$closeness))[out$site]
  out$assembly <- assembly
  out$dispersal <- dispersal
  out
}

slope <- function(d) {
  fit <- stats::glm(richness ~ cz, family = stats::quasipoisson, data = d)
  ci <- stats::confint.default(fit)["cz", ]
  c(slope = unname(stats::coef(fit)["cz"]), lower = ci[[1]], upper = ci[[2]])
}

interaction_ci <- function(d, term) {
  fit <- stats::glm(stats::as.formula(paste("richness ~ cz *", term)),
                    family = stats::quasipoisson, data = d)
  nm <- grep("^cz:", names(stats::coef(fit)), value = TRUE)
  ci <- stats::confint.default(fit)[nm, ]
  c(estimate = unname(stats::coef(fit)[nm]), lower = ci[[1]], upper = ci[[2]])
}

judge_d3 <- function(res) {
  key <- function(a, s) res[res$assembly == a & res$dispersal == s, ]
  sl <- t(mapply(function(a, s) slope(key(a, s)), scenarios$assembly, scenarios$dispersal))
  slopes <- cbind(scenarios, sl, mean_richness = mapply(function(a, s) mean(key(a, s)$richness),
                                                        scenarios$assembly,
                                                        scenarios$dispersal))
  get <- function(a, s) slopes[slopes$assembly == a & slopes$dispersal == s, ]
  da <- res[res$assembly == "dispersal", ]
  da$weak <- factor(da$dispersal == "weak")  # interaction: weak minus strong
  int_b <- interaction_ci(da, "weak")
  int_e <- lapply(c("weak", "strong"), function(s) {
    d <- res[res$assembly != "dispersal" & res$dispersal == s, ]
    d$head <- factor(d$assembly == "niche_headwater")  # headwater minus whole
    interaction_ci(d, "head")
  })
  crit <- data.frame(
    criterion = c("a", "b", "c", "d", "e", "f"),
    pass = c(get("dispersal", "weak")$lower > 0,
             int_b[["lower"]] > 0,
             abs(get("dispersal", "strong")$slope) < 0.25 * get("dispersal", "weak")$slope,
             get("niche_whole", "weak")$lower > 0 && get("niche_whole", "strong")$lower > 0,
             all(vapply(int_e, function(x) x[["upper"]] < 0, logical(1))),
             all(vapply(unique(scenarios$assembly), function(a) {
               get(a, "strong")$mean_richness > get(a, "weak")$mean_richness
             }, logical(1)))))
  list(slopes = slopes, interaction_b = int_b,
       interaction_e = stats::setNames(int_e, c("weak", "strong")), criteria = crit)
}

if (sys.nframe() == 0 && their_network) {
  devtools::load_all(quiet = TRUE)
  options(comdynamite.cite = FALSE)
  stopifnot(file.exists(path.expand(their_file)))
  set.seed(seed + 1)
  nw <- read_their_network()
  out <- lapply(c(0.3, 0.7), function(ns) {
    res <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
      stamp("D3 (their network, sigma ", ns, "): ", scenarios$assembly[i], ", ",
            scenarios$dispersal[i], " dispersal")
      run_scenario(nw, scenarios$assembly[i], scenarios$dispersal[i], niche_sigma = ns,
                   draw = "with_replacement")
    }))
    d3 <- judge_d3(res)
    print(d3$slopes)
    print(d3$criteria)
    list(niche_sigma = ns, d3 = d3, richness = res)
  })
  tmp <- paste0(out_file, ".tmp")
  saveRDS(list(network = nw[c("v", "closeness")], runs = out, seed = seed + 1,
               date = Sys.time()), tmp)
  file.rename(tmp, out_file)
  stamp("saved ", out_file)
} else if (sys.nframe() == 0) {
  devtools::load_all(quiet = TRUE)
  set.seed(seed)
  nw <- make_network()
  stamp("network: ", n_sites, " sites, ", sum(nw$confluence), " confluences")
  d1 <- check_d1(nw)
  stamp("D1: ", sum(d1$pass), " of ", nrow(d1), " pass")
  d2 <- check_d2(nw)
  stamp("D2: ", sum(d2$pass), " of ", nrow(d2), " pass")
  res <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
    stamp("D3: ", scenarios$assembly[i], ", ", scenarios$dispersal[i], " dispersal")
    run_scenario(nw, scenarios$assembly[i], scenarios$dispersal[i])
  }))
  d3 <- judge_d3(res)
  print(d3$slopes)
  print(d3$criteria)
  saveRDS(list(network = nw[c("v", "confluence", "closeness")], d1 = d1, d2 = d2,
               d3 = d3, richness = res, seed = seed, date = Sys.time()), out_file)
  stamp("saved ", out_file)
}

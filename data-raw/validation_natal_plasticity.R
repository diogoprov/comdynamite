# Validation of natal plasticity in simulate_individuals()
# (`individual_control(plasticity = "natal")`, issue #229). All data are simulated.
#
# Background. With `plasticity = "developmental"` the plastic part of a recruit is set by the
# environment of the site (microsite, on survival) where it settles, after dispersal. In
# organisms whose larvae develop in the natal site and disperse as juveniles (pond-breeding
# anurans), immigrants carry the plastic phenotype of their origin. With post-dispersal
# plasticity migration never dilutes plastic divergence; with natal plasticity it dilutes it
# by the immigrant share of the last generation, without accumulating, because each
# generation develops anew in its natal site. Item C5 of the second IBM pilot of a study of
# within-pond phenotypic variance (prediction P3 depends on it).
#
# The option (design fixed with these criteria, 2026-12-07). With `plasticity = "natal"` the
# plastic part of an individual is computed when it is born, before dispersal, from the
# environment of its mother at that step: on fecundity, that of the site of the mother at the
# step of reproduction (recruitment = "lottery" and "viability"; with viability, the
# offspring is selected in the site it reached with the plastic part of its natal site); on
# survival, that of the microsite of the mother at the step of the birth (microsite_sd
# included). It is fixed for life. Founders get the plastic part of their own site
# (microsite) at step 1, as with "developmental". No random draw is added or moved.
#
# Criteria, fixed and committed before implementing and running (2026-12-07):
#   N0. Existing options unchanged: the cases of tests/testthat/helper-individuals-v0.R
#       against tests/testthat/fixtures/individuals_v0.rds (identical()), and
#       "developmental" and "labile" runs with plasticity identical to those of the code
#       before the option (site-scales at 0bccb18f) for a seed, in both life cycles and both
#       recruitment modes; checked in the tests against stored digests or a stored fixture.
#   N1. Natal and developmental coincide without dispersal: with dispersal = 0 and
#       microsite_sd = 0, "natal" gives an output identical() to "developmental" in both life
#       cycles and both recruitment modes, one and two traits, with G, E and selection on.
#   N2. Exact carry-over: two sites with environments 0 and 10, plasticity b = 0.5 (reference
#       E0 = 5), G = 0, E = 0, no selection (sigma = Inf), dispersal = 1 (every offspring goes
#       to the other site), 10 steps, snapshots at every step from 2 on. With "natal", every
#       individual born after step 1 has the phenotype optimum + b (e_other - E0) of the site
#       it does not live in (on survival, the individuals born in the run); with
#       "developmental", that of its own site. In all three cycles (survival, lottery,
#       viability). Criterion: identical() between phenotypes and the expression.
#   N3. Dilution without accumulation. The sites of N2 with dispersal m in {0.05, 0.2},
#       fecundity (lottery and viability, sigma = Inf so that viability is neutral), 2000
#       microsites per site, G = 0, E = 1, 50 generations, statistics over steps 2 to 50,
#       seeds 9301 + cell, every step recorded. Criteria: (a) exact carry-over: with G = 0
#       every plastic part is b (e_1 - E0) or b (e_2 - E0), and the number of recruits whose
#       plastic part is that of the site they do not live in, summed over the two sites,
#       equals the `immigrants` of `demography` at that step (demography records totals over
#       sites); (b) averaged over steps, the mean phenotype of site 1 is within
#       0.02 |b (e_1 - e_2)| of (1 - m) b (e_1 - E0) + m b (e_2 - E0) (the immigrant share is
#       about m with sites of equal size);
#       (c) with "developmental" the mean plastic part of site j is b (e_j - E0) exactly at
#       every step.
#   Tests of the package: an unknown value of `plasticity` stops; "natal" without plasticity
#   in evolution_control() runs as no plasticity.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Results (2026-12-07, full run, 1 s on 8 cores, with the code of commit de628401 and the
# criteria of commit 26999c30). No criterion was changed. All of N0 to N3 passed. The
# script was run in full twice, before and after the commit of the code, with the same
# numbers; before them it was run with NATAL_SMOKE=1, to check that it runs.
# Choices left to the implementation: the fixture of N0 for the code before the option
# (tests/testthat/fixtures/individuals_pre_natal.rds) was written by
# data-raw/individuals_pre_natal_fixtures.R in an export of commit 0bccb18f, with the cases
# of tests/testthat/helper-individuals-natal.R; the outputs of N0 and N1 are compared
# without `control`, which holds the setting; where the header gives no value: r_max 5,
# seeds 9101 (N1) and 9201 (N2), cells of N3 numbered 1 to 4 (lottery m = 0.05 and 0.2,
# viability m = 0.05 and 0.2; seeds 9302 to 9305), optimum 3 in N2 and 0 in N3; N1 on a
# 3 x 3 torus with two species, 100 founders per site, 30 steps, plasticity 0.4 (0.4 and
# 0.2 with two traits), G = 4, E = 2, sigma = 20 (3 on the second axis); N2 with 200
# founders per site (survival: 400 microsites, capacity 300, birth 2 and mortality 0.1,
# the defaults; fecundity: 200 microsites); N3 with 2000 founders per site.
# N0: (a) the eight cases of helper-individuals-v0.R were identical to the fixtures.
#    (b) The twelve runs with plasticity in an environment that changes in time (survival,
#    lottery and viability x "developmental" and "labile" x one and two traits; 9 sites, 12
#    steps, dispersal 0.2, snapshots) were identical to those of the code of 0bccb18f.
# N1: in the six cells (survival, lottery, viability x one and two traits) the output of
#    "natal" was identical to that of "developmental" (900 individuals at the end on
#    fecundity, 1428 and 1458 on survival; plastic parts not zero). Not a criterion: with
#    dispersal 0.2 the two settings differed in all six.
# N2: in the three cycles and the nine snapshots (steps 2 to 10), the phenotypes were
#    identical to optimum + b (e - E0) with e of the other site under "natal" and of the
#    own site under "developmental": 400 individuals per snapshot on fecundity (4000
#    recruits over the run, all immigrants), 293 to 428 born in the run per snapshot on
#    survival (739 recruits, all immigrants).
# N3, steps 2 to 50 (98 000 recruits per site and cell):
#    (a) every plastic part was -2.5 or 2.5, and the recruits with the plastic part of the
#    other site equalled the `immigrants` at each of the 49 steps: lottery m = 0.05, 9582;
#    lottery m = 0.2, 39 088; viability m = 0.05, 9839; viability m = 0.2, 38 965.
#    (b) mean phenotype of site 1 against (1 - m) b (e_1 - E0) + m b (e_2 - E0) (limit
#    0.1): lottery m = 0.05, -2.2562 against -2.25 (-0.0062); lottery m = 0.2, -1.5010
#    against -1.5 (-0.0010); viability m = 0.05, -2.2575 against -2.25 (-0.0075);
#    viability m = 0.2, -1.4962 against -1.5 (+0.0038). The mean share of recruits of site
#    1 with the plastic part of site 2 was 0.0491, 0.2007, 0.0497 and 0.2000.
#    (c) with "developmental", the plastic part of every individual and the
#    `plastic_history` of each site were b (e_j - E0) at each of the 49 steps, in the four
#    cells (mean phenotype of site 1: -2.5018, -2.5043, -2.5062 and -2.4961).
#    Not a criterion (no accumulation): the slope of the mean phenotype of site 1 on the
#    step was +0.0002, -0.0007, +0.0002 and -0.0006 per generation, and at no step did it
#    depart by more than 0.064 from the dilution by the share of immigrants of that step
#    (the mean of 2000 deviations with E = 1 has a standard deviation of 0.022).
#
# Run from the root of the package: Rscript data-raw/validation_natal_plasticity.R
# The results are saved in data-raw/validation_natal_plasticity.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).

library(parallel)

# Settings ----
n_cores <- 8
smoke <- nzchar(Sys.getenv("NATAL_SMOKE"))
out_file <- "data-raw/validation_natal_plasticity.rds"

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
size <- function(full, tiny) if (smoke) tiny else full
# the three cycles: selection on survival, and on fecundity with each kind of recruitment
modes <- list(
  survival = function(n, ...) {
    individual_control(microsites = 2 * n, capacity = 1.5 * n, snapshots = TRUE, ...)
  },
  lottery = function(n, ...) {
    individual_control(selection = "fecundity", microsites = n, snapshots = TRUE, ...)
  },
  viability = function(n, ...) {
    individual_control(selection = "fecundity", recruitment = "viability", microsites = n,
                       snapshots = TRUE, ...)
  })
# a run without `control`, which holds the setting compared
strip <- function(sim) {
  sim <- unclass(sim)
  sim[setdiff(names(sim), "control")]
}
# the two sites of N2 and N3: environments 0 and 10, reference E0 = 5, slope 0.5
pair_env <- c(site1 = 0, site2 = 10)
pair_b <- 0.5
pair_ref <- mean(pair_env)
pair_part <- pair_b * (pair_env - pair_ref)
pair_run <- function(mode, plasticity, dispersal, n, n_steps, record, seed, optimum = 0,
                     env_var = 0) {
  ls <- landscape_implicit(2)
  ls$env <- unname(pair_env)
  set.seed(seed)
  simulate_individuals(
    ls, data.frame(optimum = optimum, sigma = Inf, r_max = 5, row.names = "sp1"),
    matrix(n, 2, 1, dimnames = list(NULL, "sp1")), dispersal = dispersal, n_steps = n_steps,
    record_steps = record,
    evolution = evolution_control(genetic_var = 0, env_var = env_var, plasticity = pair_b),
    control = modes[[mode]](n, plasticity = plasticity))
}

# N0: the existing options ----
n0 <- function() {
  source("tests/testthat/helper-individuals-v0.R", local = TRUE)
  source("tests/testthat/helper-individuals-natal.R", local = TRUE)
  against <- function(cases, file) {
    old <- readRDS(file)
    vapply(names(cases), function(case) {
      identical(individuals_v0_strip(cases[[case]]()), old[[case]])
    }, logical(1))
  }
  # (a) the engine before plasticity (afd362c9); (b) "developmental" and "labile" with
  # plasticity in the engine before the option (0bccb18f): three cycles x two settings x
  # one and two traits, in an environment that changes in time
  v0 <- against(individuals_v0_cases(), "tests/testthat/fixtures/individuals_v0.rds")
  pre_natal <- against(individuals_pre_natal_cases(),
                       "tests/testthat/fixtures/individuals_pre_natal.rds")
  list(v0 = v0, pre_natal = pre_natal, pass = all(v0) && all(pre_natal))
}

# N1: natal and developmental without dispersal ----
n1 <- function() {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  n <- size(100, 20)
  steps <- size(30, 8)
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  axis2 <- data.frame(optimum = c(0, 1), sigma = 3, r_max = 1, row.names = sp)
  initial <- cbind(sp1 = (ls$env == 40) * n, sp2 = (ls$env == 60) * n)
  run <- function(mode, plasticity, two, dispersal = 0) {
    set.seed(9101)
    control <- modes[[mode]](n, microsite_sd = 0, plasticity = plasticity)
    if (!two) {
      return(simulate_individuals(
        ls, traits, initial, dispersal = dispersal, n_steps = steps,
        record_steps = c(steps %/% 2, steps),
        evolution = evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.4),
        control = control))
    }
    simulate_individuals(
      ls, list(axis1 = traits, axis2 = axis2), initial, dispersal = dispersal,
      n_steps = steps, record_steps = c(steps %/% 2, steps),
      env = data.frame(axis1 = ls$env, axis2 = rep(c(0, 1, 2), 3)),
      evolution = evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2),
                                    env_var = matrix(c(2, -0.5, -0.5, 1), 2),
                                    plasticity = c(0.4, 0.2)),
      control = control)
  }
  grid <- expand.grid(mode = names(modes), two = c(FALSE, TRUE), stringsAsFactors = FALSE)
  cells <- lapply(seq_len(nrow(grid)), function(i) {
    natal <- run(grid$mode[i], "natal", grid$two[i])
    developmental <- run(grid$mode[i], "developmental", grid$two[i])
    list(same = identical(strip(natal), strip(developmental)),
         # the comparison is not empty: the option was read, the plastic parts are not
         # zero, and (not a criterion) the two settings differ once there is dispersal
         setting = natal$control$plasticity,
         plastic = any(natal$evolution$plastic != 0, na.rm = TRUE),
         individuals = sum(natal$abundance),
         differ_with_dispersal = !identical(
           strip(run(grid$mode[i], "natal", grid$two[i], 0.2)),
           strip(run(grid$mode[i], "developmental", grid$two[i], 0.2))))
  })
  names(cells) <- paste(grid$mode, ifelse(grid$two, "two", "one"), sep = "_")
  same <- vapply(cells, function(x) x$same, logical(1))
  list(cells = cells, same = same, pass = all(same))
}

# N2: exact carry-over with dispersal 1 ----
n2 <- function() {
  n <- size(200, 20)
  steps <- 10
  optimum <- 3
  other <- c(site1 = "site2", site2 = "site1")
  cells <- lapply(names(modes), function(mode) {
    out <- lapply(c(natal = "natal", developmental = "developmental"), function(plasticity) {
      sim <- pair_run(mode, plasticity, 1, n, steps, 2:steps, 9201, optimum = optimum)
      by_step <- vapply(sim$individuals, function(ind) {
        # on survival, the individuals born in the run (the founders have the first 2 n
        # identifiers); on fecundity, every individual from step 2 on was born in it
        ind <- ind[ind$id > 2 * n, ]
        from <- if (plasticity == "natal") other[ind$site] else ind$site
        c(n = nrow(ind),
          same = identical(ind$phenotype, optimum + pair_b * (unname(pair_env[from]) -
                                                                 pair_ref)))
      }, numeric(2))
      list(snapshots = ncol(by_step), individuals = by_step["n", ],
           same = by_step["same", ] == 1,
           immigrants = sum(sim$demography[, "immigrants"]),
           recruits = sum(sim$demography[, "recruits"]))
    })
    out$pass <- all(out$natal$same, out$developmental$same) &&
      all(out$natal$individuals > 0, out$developmental$individuals > 0)
    out
  })
  names(cells) <- names(modes)
  list(cells = cells, pass = all(vapply(cells, function(x) x$pass, logical(1))))
}

# N3: dilution without accumulation ----
n3_grid <- expand.grid(m = c(0.05, 0.2), mode = c("lottery", "viability"),
                       stringsAsFactors = FALSE)
n3_cell <- function(cell) {
  m <- n3_grid$m[cell]
  mode <- n3_grid$mode[cell]
  n <- size(2000, 100)
  steps <- size(50, 10)
  keep <- 2:steps
  run <- function(plasticity) {
    pair_run(mode, plasticity, m, n, steps, seq_len(steps), 9301 + cell, env_var = 1)
  }
  natal <- run("natal")
  developmental <- run("developmental")
  # (a) every plastic part is that of one of the two sites, and the recruits with that of
  # the site in which they do not live are the immigrants of the step
  by_step <- vapply(keep, function(step) {
    ind <- natal$individuals[[step]]
    site1 <- ind$site == "site1"
    c(two_values = all(ind$plastic %in% pair_part),
      foreign = sum(ind$plastic != pair_part[ind$site]),
      immigrants = natal$demography[step, "immigrants"],
      recruits = natal$demography[step, "recruits"],
      phenotype1 = mean(ind$phenotype[site1]),
      share1 = mean(ind$plastic[site1] != pair_part[["site1"]]))
  }, numeric(6))
  rownames(by_step) <- c("two_values", "foreign", "immigrants", "recruits", "phenotype1",
                         "share1")
  pass_a <- all(by_step["two_values", ] == 1) &&
    identical(as.integer(by_step["foreign", ]), as.integer(by_step["immigrants", ]))
  # (b) the mean phenotype of site 1 over the steps against the dilution by the share m
  expected <- (1 - m) * pair_part[["site1"]] + m * pair_part[["site2"]]
  observed <- mean(by_step["phenotype1", ])
  limit <- 0.02 * abs(pair_b * (pair_env[["site1"]] - pair_env[["site2"]]))
  pass_b <- abs(observed - expected) <= limit
  # (c) with "developmental" the mean plastic part of each site is that of the site, at
  # every step: from the individuals and from `plastic_history`
  own <- vapply(keep, function(step) {
    ind <- developmental$individuals[[step]]
    identical(ind$plastic, unname(pair_part[ind$site])) &&
      identical(as.vector(developmental$evolution$plastic_history[, 1, step]),
                unname(pair_part))
  }, logical(1))
  pass_c <- all(own)
  list(m = m, mode = mode, seed = 9301 + cell, n = n, steps = steps,
       foreign = sum(by_step["foreign", ]), immigrants = sum(by_step["immigrants", ]),
       recruits = sum(by_step["recruits", ]),
       steps_equal = sum(by_step["foreign", ] == by_step["immigrants", ]),
       two_values = all(by_step["two_values", ] == 1),
       observed = observed, expected = expected, departure = observed - expected,
       limit = limit, share1 = mean(by_step["share1", ]),
       # not a criterion: the mean phenotype of site 1 at each step against the dilution
       # by the share of immigrants of that step (no accumulation), and its trend in time
       no_accumulation = max(abs(by_step["phenotype1", ] -
                                   ((1 - by_step["share1", ]) * pair_part[["site1"]] +
                                      by_step["share1", ] * pair_part[["site2"]]))),
       trend = unname(stats::coef(stats::lm(by_step["phenotype1", ] ~ keep))[2]),
       developmental_phenotype1 = mean(vapply(keep, function(step) {
         ind <- developmental$individuals[[step]]
         mean(ind$phenotype[ind$site == "site1"])
       }, numeric(1))),
       developmental_own = sum(own), by_step = by_step,
       pass_a = pass_a, pass_b = pass_b, pass_c = pass_c,
       pass = pass_a && pass_b && pass_c)
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()
  stamp("N0")
  res <- list(n0 = n0())
  stamp("N0", if (isTRUE(res$n0$pass)) " passed" else " FAILED")
  # the other criteria are independent runs, each with its own seed
  tasks <- c(list(n1 = n1, n2 = n2),
             stats::setNames(lapply(seq_len(nrow(n3_grid)), function(cell) {
               function() n3_cell(cell)
             }), paste0("n3_", n3_grid$mode, "_m", n3_grid$m)))
  stamp("N1 to N3: ", length(tasks), " runs on ", n_cores, " cores")
  done <- mclapply(names(tasks), function(name) {
    out <- tryCatch(tasks[[name]](), error = function(e) list(error = conditionMessage(e),
                                                              pass = FALSE))
    stamp(name, if (isTRUE(out$pass)) " passed" else " FAILED")
    out
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  res <- c(res, stats::setNames(done, names(tasks)))
  res$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  stamp("done in ", round(res$minutes, 2), " min")
  if (!smoke) saveRDS(res, out_file)
  # the tables by step of N3 are in the saved file
  print(lapply(res, function(r) if (is.list(r)) r[names(r) != "by_step"] else r))
  stamp("all passed: ", all(vapply(res[names(res) != "minutes"], function(r) isTRUE(r$pass),
                                   logical(1))))
}

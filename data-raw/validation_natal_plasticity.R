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
# Run from the root of the package: Rscript data-raw/validation_natal_plasticity.R
# The results are saved in data-raw/validation_natal_plasticity.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).

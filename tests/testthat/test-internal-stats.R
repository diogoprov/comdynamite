# internal = TRUE of summary_stats(): the internal structure among sites and among species

int_comm <- function() {
  set.seed(11)
  comm <- matrix(stats::rpois(8 * 6, rep(c(1, 4, 8, 0.5, 2, 6), each = 8) *
                                rep(seq(0.2, 2, length.out = 8), 6)),
                 8, 6, dimnames = list(paste0("s", 1:8), paste0("sp", 1:6)))
  comm[3, ] <- 0
  comm
}

test_that("LCBD and SCBD match adespatial::beta.div() with the Hellinger distance", {
  skip_if_not_installed("adespatial")
  comm <- int_comm()
  shares <- beta_contributions(comm)
  ref <- adespatial::beta.div(comm[rowSums(comm) > 0, ], method = "hellinger", nperm = 0)
  expect_equal(unname(shares$lcbd), unname(ref$LCBD))
  expect_equal(unname(shares$scbd), unname(ref$SCBD))
  expect_identical(shares$sites, which(rowSums(comm) > 0))
})

test_that("each statistic is what its definition says", {
  comm <- int_comm()
  env <- seq(-1, 2.5, length.out = 8)
  coords <- cbind(x = c(0, 1, 2, 3, 0, 1, 2, 7), y = c(0, 0, 0, 0, 1, 1, 1, 5))
  s <- summary_stats(comm, env = env, coords = coords, internal = TRUE, n_null = 2)
  inner <- s[startsWith(names(s), "int_")]
  expect_identical(names(inner),
                   c("int_alpha_sd", "int_alpha_env", "int_alpha_isolation", "int_lcbd_cv",
                     "int_lcbd_alpha", "int_lcbd_env", "int_lcbd_isolation", "int_scbd_cv",
                     "int_scbd_occupancy", "int_abundance_occupancy",
                     "int_breadth_occupancy", "int_marginality_occupancy"))
  # the rest of the vector is unchanged
  expect_identical(s[!startsWith(names(s), "int_")],
                   summary_stats(comm, env = env, coords = coords, n_null = 2))
  richness <- rowSums(comm > 0)
  distinct <- abs(env - mean(env))
  isolation <- rowMeans(as.matrix(stats::dist(coords))) * 8 / 7
  used <- rowSums(comm) > 0
  h <- sqrt(comm[used, ] / rowSums(comm[used, ]))
  sq <- sweep(h, 2, colMeans(h))^2
  lcbd <- rowSums(sq) / sum(sq)
  scbd <- colSums(sq) / sum(sq)
  present <- colSums(comm) > 0
  occupancy <- colMeans(comm > 0)[present]
  w <- sweep(comm[, present], 2, colSums(comm[, present]), "/")
  position <- colSums(w * env)
  breadth <- sqrt(colSums(w * outer(env, position, "-")^2))
  expect_equal(inner[["int_alpha_sd"]], stats::sd(richness))
  expect_equal(inner[["int_alpha_env"]], stats::cor(richness, distinct))
  expect_equal(inner[["int_alpha_isolation"]], stats::cor(richness, isolation))
  expect_equal(inner[["int_lcbd_cv"]], stats::sd(lcbd) / mean(lcbd))
  expect_equal(inner[["int_lcbd_alpha"]], stats::cor(lcbd, richness[used]))
  expect_equal(inner[["int_lcbd_env"]], stats::cor(lcbd, distinct[used]))
  expect_equal(inner[["int_lcbd_isolation"]], stats::cor(lcbd, isolation[used]))
  expect_equal(inner[["int_scbd_cv"]], stats::sd(scbd[present]) / mean(scbd[present]))
  expect_equal(inner[["int_scbd_occupancy"]], stats::cor(scbd[present], occupancy))
  expect_equal(inner[["int_abundance_occupancy"]],
               stats::cor(log(colSums(comm) / colSums(comm > 0))[present], occupancy))
  expect_equal(inner[["int_breadth_occupancy"]], stats::cor(breadth, occupancy))
  expect_equal(inner[["int_marginality_occupancy"]],
               stats::cor(abs(position - mean(env)), occupancy))
})

test_that("missing inputs and degenerate data give NA, with the same names", {
  comm <- int_comm()
  full <- summary_stats(comm, internal = TRUE, n_null = 2)
  inner <- full[startsWith(names(full), "int_")]
  expect_length(inner, 12)
  expect_true(all(is.na(inner[c("int_alpha_env", "int_lcbd_env", "int_breadth_occupancy",
                                "int_marginality_occupancy", "int_alpha_isolation",
                                "int_lcbd_isolation")])))
  # 0/1 data: the abundance where present has no variance
  pa <- summary_stats((comm > 0) * 1, internal = TRUE, n_null = 2)
  expect_true(is.na(pa[["int_abundance_occupancy"]]))
  expect_false(is.na(pa[["int_lcbd_cv"]]))
  # one site with individuals, or all sites alike: no contributions to beta diversity
  one <- comm
  one[-1, ] <- 0
  s1 <- summary_stats(one, internal = TRUE, n_null = 2)
  expect_true(all(is.na(s1[c("int_lcbd_cv", "int_scbd_cv", "int_scbd_occupancy")])))
  same <- matrix(3, 5, 4, dimnames = list(NULL, paste0("sp", 1:4)))
  s2 <- summary_stats(same, internal = TRUE, n_null = 2)
  expect_true(is.na(s2[["int_lcbd_cv"]]))
  expect_equal(s2[["int_alpha_sd"]], 0)
  # no individuals at all
  empty <- summary_stats(same * 0, internal = TRUE, n_null = 2)
  expect_length(empty[startsWith(names(empty), "int_")], 12)
  expect_error(summary_stats(comm, internal = NA), "`internal` must be TRUE or FALSE")
  # a single site has no isolation
  expect_identical(site_isolation(cbind(x = 1, y = 2)), NA_real_)
  expect_equal(unname(site_isolation(cbind(x = c(0, 3, 0), y = c(0, 0, 4)))), c(3.5, 4, 4.5))
})

test_that("simulations and mc_data take env and coords from their parts", {
  set.seed(2)
  tr <- data.frame(optimum = c(20, 50, 80), sigma = 15, r_max = 3,
                   row.names = c("a", "b", "c"))
  alpha <- matrix(0.02, 3, 3, dimnames = list(rownames(tr), rownames(tr)))
  sim <- simulate_metacommunity(landscape_grid(side = 4), tr, alpha,
                                n_steps = 40, seed_steps = 1:5)
  s <- summary_stats(sim, internal = TRUE, n_null = 2)
  explicit <- summary_stats(sim$abundance, env = sim_niche(sim)$env, coords = sim$landscape$coords,
                            internal = TRUE, n_null = 2)
  int <- startsWith(names(s), "int_")
  expect_equal(s[int], explicit[startsWith(names(explicit), "int_")])
  expect_false(is.na(s[["int_lcbd_env"]]))
  expect_false(is.na(s[["int_lcbd_isolation"]]))
})

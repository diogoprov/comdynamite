# neutral_correlograms(), the protocol of Diniz-Filho et al. (2012): the checks of the inputs,
# Moran's I and its test against values of spdep, the Manhattan distance, the Mantel test,
# the variation partitioning against vegan, and the predictions on simulated surfaces.

nc_grid <- function(side = 12, n_species = 10, n_env = 0, seed = 2) {
  set.seed(seed)
  coords <- expand.grid(x = seq_len(side), y = seq_len(side))
  near <- exp(-as.matrix(stats::dist(coords)) / 2)
  comm <- sapply(seq_len(n_species), function(i) {
    as.numeric(near %*% stats::rnorm(nrow(coords))) + if (i <= n_env) 1.5 * coords$x else 0
  })
  colnames(comm) <- paste0("sp", seq_len(n_species))
  list(coords = coords, comm = comm, env = cbind(east = coords$x))
}

test_that("the inputs of neutral_correlograms() are checked", {
  g <- nc_grid(side = 6, n_species = 4)
  run <- function(...) neutral_correlograms(g$comm, g$coords, n_perm = 9, ...)
  expect_error(neutral_correlograms(g$comm[1:4, ], g$coords[1:4, ]), "at least 5 sites")
  expect_error(neutral_correlograms(g$comm, g$coords[-1, ]), "has 35 rows")
  bad <- g$comm
  bad[1, 1] <- NA
  expect_error(neutral_correlograms(bad, g$coords), "missing values")
  expect_error(neutral_correlograms(unname(g$comm), g$coords), "species names")
  expect_error(neutral_correlograms(g$comm[, 1:2], g$coords), "at least 3 species")
  expect_error(run(n_classes = 1), "n_classes")
  expect_error(run(level = 1), "level")
  expect_error(run(space = g$env), "`space` needs `env`")
  expect_error(neutral_correlograms(g$comm, rbind(g$coords[1, ], g$coords[-36, ])),
               "same position")
  chars <- g$comm
  chars[] <- as.character(chars)
  expect_error(neutral_correlograms(chars, g$coords), "must be numbers")
  inf <- g$comm
  inf[2, 2] <- Inf
  expect_error(neutral_correlograms(inf, g$coords), "infinite values")
  set.seed(1)
  many <- matrix(stats::rnorm(36 * 34), 36, dimnames = list(NULL, paste0("s", 1:34)))
  expect_error(neutral_correlograms(g$comm, g$coords, env = g$env, space = many, n_perm = 9),
               "too few sites")
  # space that adds nothing to env leaves no pure spatial variation to analyse
  expect_warning(out <- neutral_correlograms(g$comm, g$coords, env = g$env,
                                             space = cbind(s = 2 * g$env[, 1]), n_classes = 4,
                                             n_perm = 9),
                 "predicts no variation")
  expect_null(out$spatial)
  expect_equal(sum(out$partition$r2_adjusted), 1, tolerance = 1e-10)
  flat <- cbind(g$comm, sp5 = 1)
  expect_warning(out <- neutral_correlograms(flat, g$coords, n_classes = 4, n_perm = 9),
                 "1 species without variation in abundance left out: sp5")
  expect_identical(nrow(out$observed$species), 4L)
})

test_that("Moran's I and its test under randomization match spdep", {
  set.seed(1)
  coords <- cbind(stats::runif(40), stats::runif(40))
  x <- cbind(a = stats::rexp(40), b = stats::rnorm(40))
  cls <- correlogram_classes(as.matrix(stats::dist(coords)), 5, "equal_width")
  mi <- moran_classes(x, cls)
  # spdep::moran.test(x, mat2listw(w, style = "B"), randomisation = TRUE,
  #                   alternative = "two.sided"), spdep 1.3, for classes 1 to 3
  expect_equal(mi$coef[, 1:3], cbind(c(-0.06908532, -0.1627607), c(0.01091506, 0.02630245),
                                     c(-0.05809173, -0.0273704)),
               tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(mi$p[, 1:3], cbind(c(0.6128772, 0.1257488), c(0.4443341, 0.2956066),
                                  c(0.5032727, 0.9726952)),
               tolerance = 1e-6, ignore_attr = TRUE)
  # the definition, with a loop over the pairs of sites of class 2
  z <- x[, 1] - mean(x[, 1])
  w <- cls$index == 2
  expect_equal(mi$coef[1, 2], length(z) / sum(w) * sum(outer(z, z) * w) / sum(z^2),
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("distance classes, Manhattan distances and the intercept follow their definitions", {
  g <- nc_grid(side = 8, n_species = 5)
  out <- neutral_correlograms(g$comm, g$coords, n_classes = 6, n_perm = 9)
  cls <- out$classes
  expect_identical(nrow(cls), 6L)
  expect_equal(sum(cls$pairs), 64 * 63 / 2)
  expect_equal(cls$upper[6], max(stats::dist(g$coords)), tolerance = 1e-10)
  cg <- out$observed$correlograms
  expect_equal(out$observed$manhattan[1, 2], sum(abs(cg[1, ] - cg[2, ])) / 6, tolerance = 1e-10)
  expect_equal(out$observed$correlation, stats::cor(g$comm), tolerance = 1e-10)
  # the intercept is the midpoint of the first class that is not significant
  p <- out$observed$p_values[1, ]
  expect_equal(out$observed$species$intercept[1], cls$midpoint[which(p > 0.05)[1]])
  expect_equal(out$observed$species$I1, unname(cg[, 1]), tolerance = 1e-10)
  # classes with the same number of pairs, and Sturges' rule by default
  set.seed(4)
  scattered <- cbind(stats::runif(64), stats::runif(64))
  eq <- neutral_correlograms(g$comm, scattered, n_classes = 6, classes = "equal_frequency",
                             n_perm = 9)
  expect_lte(diff(range(eq$classes$pairs)), 1)
  def <- neutral_correlograms(g$comm, g$coords, n_perm = 9)
  expect_equal(nrow(def$classes), grDevices::nclass.Sturges(stats::dist(g$coords)))
})

test_that("the Mantel test permutes species and gives a two-sided p-value", {
  set.seed(3)
  a <- as.matrix(stats::dist(matrix(stats::rnorm(24), 8)))
  b <- -a + matrix(stats::rnorm(64, 0, 0.01), 8)
  b <- (b + t(b)) / 2
  m <- correlogram_mantel(a, b, 199)
  expect_lt(m[["r"]], -0.99)
  expect_equal(m[["p_value"]], 1 / 200)
  expect_equal(m[["mean_manhattan"]], mean(a[lower.tri(a)]))
})

test_that("the variation partitioning matches vegan and the pure spatial abundances", {
  skip_if_not_installed("vegan")
  g <- nc_grid(side = 8, n_species = 6, n_env = 3)
  space <- pcnm_vectors(as.matrix(stats::dist(g$coords)), NULL,
                        correlogram_classes(as.matrix(stats::dist(g$coords)), 8, "equal_width"),
                        0.1)
  out <- neutral_correlograms(g$comm, g$coords, env = g$env, space = space[, 1:6],
                              n_classes = 8, n_perm = 9)
  vp <- vegan::varpart(g$comm, g$env, space[, 1:6])
  # vegan orders the fractions as X1 alone, X2 alone, shared, residual
  ref <- vp$part$indfract$Adj.R.square[c(1, 3, 2, 4)]
  expect_equal(out$partition$r2_adjusted, ref, tolerance = 1e-8)
  expect_identical(out$n_space, 6L)
  # the pure spatial abundances: fitted with environment and space minus environment alone
  y <- scale(g$comm, scale = FALSE)
  both <- stats::lm.fit(cbind(1, g$env, space[, 1:6]), y)$fitted.values
  env_only <- stats::lm.fit(cbind(1, g$env), y)$fitted.values
  expect_equal(unname(stats::cor(both - env_only)), unname(out$spatial$correlation),
               tolerance = 1e-8)
})

test_that("PCNM eigenvectors are kept by their Moran's I, with the truncation of the tree", {
  g <- nc_grid(side = 8, n_species = 4)
  d <- as.matrix(stats::dist(g$coords))
  expect_equal(mst_longest(d), 1)
  cls <- correlogram_classes(d, 8, "equal_width")
  v <- pcnm_vectors(d, NULL, cls, 0.1)
  expect_true(ncol(v) > 5)
  expect_true(all(moran_classes(v, cls)$coef[, 1] > 0.1))
  expect_equal(colSums(v), rep(0, ncol(v)), tolerance = 1e-8, ignore_attr = TRUE)
  expect_null(pcnm_vectors(d, NULL, cls, 0.99999))
  expect_error(neutral_correlograms(g$comm, g$coords, env = g$env, n_classes = 8,
                                    mem_moran = 0.99999, n_perm = 9),
               "no PCNM eigenvector")
})

test_that("the predictions of Diniz-Filho et al. (2012) appear in simulated surfaces", {
  # independent smooth surfaces: uncorrelated abundances and a Mantel r near 0; half the
  # species on a common gradient: correlated abundances and a negative Mantel r, which the
  # pure spatial fraction removes
  neutral <- nc_grid(side = 16, n_species = 16)
  out <- neutral_correlograms(neutral$comm, neutral$coords, n_classes = 10, n_perm = 199)
  expect_lt(abs(out$observed$mantel[["mean_correlation"]]), 0.1)
  expect_gt(out$observed$mantel[["p_value"]], 0.05)
  expect_true(all(out$observed$species$I1 > 0.3))
  niche <- nc_grid(side = 16, n_species = 16, n_env = 8)
  out <- neutral_correlograms(niche$comm, niche$coords, env = niche$env, n_classes = 10,
                              n_perm = 199)
  expect_lt(out$observed$mantel[["r"]], -0.3)
  expect_lt(out$observed$mantel[["p_value"]], 0.05)
  expect_gt(out$partition$r2_adjusted[2], 0.3)
  expect_gt(out$spatial$mantel[["p_value"]], 0.05)
  expect_lt(abs(out$spatial$mantel[["mean_correlation"]]), 0.1)
  expect_output(print(out), "Pure spatial abundances \\[c\\]")
  expect_output(print(out), "Adjusted fractions")
})

test_that("plot_neutral_correlograms() draws both sets of correlograms", {
  skip_if_not_installed("ggplot2", "3.5.0")
  g <- nc_grid(side = 8, n_species = 4, n_env = 2)
  out <- neutral_correlograms(g$comm, g$coords, env = g$env, n_classes = 6, n_perm = 9)
  p <- plot_neutral_correlograms(out)
  expect_s3_class(p, "ggplot")
  expect_identical(levels(p$data$panel), c("Abundances", "Pure spatial fraction [c]"))
  expect_identical(nrow(p$data), 2L * 4L * 6L)
  expect_error(plot_neutral_correlograms(list()), "must come from neutral_correlograms")
  expect_error(plot_neutral_correlograms(out, labels = NA), "labels")
  expect_error(plot_neutral_correlograms(out, label_size = 0), "label_size")
})

test_that("plot_neutral_correlograms() labels each correlogram with its species", {
  skip_if_not_installed("ggplot2", "3.5.0")
  g <- nc_grid(side = 8, n_species = 4, n_env = 2)
  colnames(g$comm) <- paste0("Genus_species", 1:4)
  out <- neutral_correlograms(g$comm, g$coords, env = g$env, n_classes = 6, n_perm = 9)
  geoms <- function(p) unname(vapply(p$layers, function(l) class(l$geom)[1], character(1)))
  expect_false(any(grepl("Text", geoms(plot_neutral_correlograms(out, labels = FALSE)))))
  # without ggrepel the labels are drawn in place
  local_mocked_bindings(has_ggrepel = function() FALSE)
  p <- plot_neutral_correlograms(out)
  expect_identical(geoms(p)[4], "GeomText")
  ends <- p$layers[[4]]$data
  expect_identical(nrow(ends), 2L * 4L)
  expect_setequal(ends$label, paste("Genus", paste0("species", 1:4)))
  expect_true(all(ends$distance == max(out$classes$midpoint)))
})

test_that("plot_neutral_correlograms() repels the labels with ggrepel", {
  skip_if_not_installed("ggplot2", "3.5.0")
  skip_if_not_installed("ggrepel")
  g <- nc_grid(side = 8, n_species = 4)
  out <- neutral_correlograms(g$comm, g$coords, n_classes = 6, n_perm = 9)
  p <- plot_neutral_correlograms(out, label_size = 2.5)
  expect_identical(class(p$layers[[4]]$geom)[1], "GeomTextRepel")
  expect_identical(nrow(p$layers[[4]]$data), 4L)
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("plot_neutral_correlograms() can colour each species", {
  skip_if_not_installed("ggplot2", "3.5.0")
  g <- nc_grid(side = 8, n_species = 4)
  out <- neutral_correlograms(g$comm, g$coords, n_classes = 6, n_perm = 9)
  expect_error(plot_neutral_correlograms(out, colour_species = "yes"), "colour_species")
  p <- plot_neutral_correlograms(out, colour_species = TRUE)
  built <- ggplot2::ggplot_build(p)
  expect_identical(length(unique(built$data[[2]]$colour)), 4L)
  # the label of a species has the colour of its line
  line <- unique(built$data[[2]][, c("group", "colour")])
  text <- built$data[[4]]
  expect_setequal(text$colour, line$colour)
  # the legend shows the species only without labels
  expect_identical(p$guides$guides$colour, "none")
  q <- plot_neutral_correlograms(out, colour_species = TRUE, labels = FALSE)
  expect_identical(q$labels$colour, "Species")
  expect_null(q$guides$guides$colour)
  expect_identical(unique(ggplot2::ggplot_build(plot_neutral_correlograms(out))$data[[2]]$colour),
                   "#0072B2")
})

test_that("summary() of neutral_correlograms() follows the definitions of its diagnostics", {
  g <- nc_grid(side = 10, n_species = 6, n_env = 3)
  out <- neutral_correlograms(g$comm, g$coords, env = g$env, n_classes = 8, n_perm = 9)
  expect_error(summary(out, threshold = 0), "threshold")
  expect_error(summary(out, adjust = "nope"), "should be one of")
  expect_error(summary(out, correction = "nope"), "should be one of")
  set.seed(5)
  s <- summary(out, n_perm = 49)
  expect_s3_class(s, "summary.neutral_correlograms")
  obs <- s$observed
  expect_identical(obs$species, colnames(g$comm))
  # the fractions of each species add to 1 and match a regression of that species alone
  expect_equal(obs$a + obs$b + obs$c + obs$d, rep(1, 6), tolerance = 1e-10)
  env_r2 <- summary(stats::lm(g$comm[, 1] ~ g$env))$adj.r.squared
  expect_equal(obs$a[1] + obs$b[1], env_r2, tolerance = 1e-10)
  # the Mantel correlation of a species is that of its rows of the two matrices
  m <- out$observed$manhattan
  r <- out$observed$correlation
  expect_equal(obs$mantel_r[2], stats::cor(m[2, -2], r[2, -2]), tolerance = 1e-10)
  expect_true(all(obs$mantel_p > 0 & obs$mantel_p <= 1))
  # partners: similar correlograms and correlated abundances, symmetric among species
  none <- summary(out, correction = "none", adjust = "none", threshold = 2, n_perm = 9)
  n <- out$n_sites
  p <- 2 * stats::pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2)
  diag(p) <- 1
  expect_identical(none$observed$partners, unname(rowSums(p < 0.05)))
  expect_identical(sum(none$observed$partners) %% 2, 0)
  expect_identical(nrow(s$spatial), 6L)
  expect_output(print(s), "not tests of neutrality")
  expect_output(print(s), "Pure spatial abundances")
})

test_that("the effective number of sites of Clifford et al. keeps false partners rare", {
  # independent smooth surfaces: with the number of sites, most pairs of species seem
  # correlated; with the effective number of sites, about `level` of them
  found <- c(clifford = 0, none = 0)
  for (seed in 1:6) {
    g <- nc_grid(side = 12, n_species = 8, seed = seed)
    out <- neutral_correlograms(g$comm, g$coords, n_classes = 10, n_perm = 9)
    for (correction in names(found)) {
      s <- summary(out, threshold = 2, adjust = "none", correction = correction, n_perm = 9)
      found[correction] <- found[correction] + sum(s$observed$partners) / 2
    }
  }
  rate <- found / (6 * 28)
  expect_gt(rate[["none"]], 0.4)
  expect_lt(rate[["clifford"]], 0.1)
})

test_that("summary() works without env and with the level of the analysis", {
  g <- nc_grid(side = 8, n_species = 4)
  out <- neutral_correlograms(g$comm, g$coords, n_classes = 6, n_perm = 9, level = 0.1)
  s <- summary(out, n_perm = 9)
  expect_identical(s$level, 0.1)
  expect_null(s$spatial)
  expect_false("a" %in% names(s$observed))
  expect_output(print(s), "4 species, 64 sites")
})

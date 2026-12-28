# rOpenSci statistical standards tested in this file (see the srr tags in R/)
#' @srrstats {EA2.0, EA2.1} Tested in this file, as described in R/srr-stats-eda.R.
#' @srrstats {G2.9} Tested in this file, as described in R/srr-stats-general.R.
NULL

tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
comm <- matrix(c(1, 0, 1, 1, 1, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1, 1), 4,
               dimnames = list(NULL, c("a", "b", "c", "d")))

test_that("the order of the species does not matter", {
  shuffled <- comm[, c("d", "b", "a", "c")]
  expect_identical(phylo_beta(shuffled, tree), phylo_beta(comm, tree))
  trait <- c(a = 1, b = 2, c = 3, d = 5)
  env <- c(1, 4, 2, 7)
  expect_equal(trait_partition(shuffled, rev(trait), env, c(2, 1, 1, 3), n_perm = 1)$fractions$r2,
               trait_partition(comm, trait, env, c(2, 1, 1, 3), n_perm = 1)$fractions$r2)
})

test_that("species in only one source are named and dropped", {
  extra <- cbind(comm, e = c(1, 0, 0, 1))
  out <- expect_warning_value(phylo_beta(extra, tree),
                              "1 species of `comm` not in the phylogeny dropped: e")
  expect_identical(out, phylo_beta(comm, tree))
  pruned <- expect_warning_value(phylo_beta(comm[, -4], tree), "not in `comm` dropped: d")
  expect_identical(pruned, phylo_beta(comm[, -4], ape::drop.tip(tree, "d")))
  expect_warning(trait_partition(comm, c(a = 1, b = 2, c = 3), 1:4, c(1, 3, 2, 2), n_perm = 1),
                 "`comm` not in `traits`")
  expect_warning(pcc_test(comm[, -4], tree, 1:4, n_perm = 2), "not in `comm` dropped: d")
  expect_warning(phylo_vector(comm[, -4], tree, 1:4, n_perm = 2), "not in `comm` dropped: d")
})

test_that("species without individuals raise no warning", {
  extra <- cbind(comm, e = 0)
  expect_no_warning(phylo_beta(extra, tree))
})

test_that("permutations without variance do not count", {
  expect_equal(permutation_p(c(1, NaN, 3), 2), 2 / 3)
})

test_that("long lists are cut", {
  expect_identical(species_list(letters[1:3]), "a, b, c")
  expect_match(species_list(letters), "and 16 more$")
})

test_that("names are required and must not repeat", {
  expect_error(phylo_beta(unname(comm), tree), "species names in its columns")
  expect_error(trait_partition(comm, c(1, 2, 3, 4), 1:4, c(1, 3, 2, 2), n_perm = 1),
               "needs species names")
  repeated <- comm
  colnames(repeated)[2] <- "a"
  expect_error(phylo_beta(repeated, tree), "repeated species: a")
  expect_error(suppressWarnings(phylo_beta(comm[, c("a", "b")] * 0 + 1, ape::rcoal(3))), "fewer than two")
  expect_error(suppressWarnings(phylo_beta(cbind(comm[, 1:2], z = 1)[, c(1, 3)] * c(0, 1, 1, 1), tree)),
               "fewer than two")
})

test_that("dropping species can empty a site", {
  lonely <- cbind(comm, e = 0)
  lonely[1, ] <- c(0, 0, 0, 0, 1)
  expect_error(suppressWarnings(phylo_beta(lonely, tree)), "at least one individual")
})

test_that("the order of the sites does not matter when they have names", {
  set.seed(3)
  sites <- paste0("s", 11:25)
  tips <- ape::rcoal(8)
  abundance <- matrix(stats::rpois(120, 2) + 1, 15, dimnames = list(sites, tips$tip.label))
  env <- stats::setNames(stats::rnorm(15), sites)
  trait <- stats::setNames(stats::rnorm(8), tips$tip.label)
  coords <- matrix(stats::runif(30), 15, dimnames = list(sites, c("x", "y")))
  o <- sample(15)
  stats_of <- function(env, coords) {
    set.seed(1)
    summary_stats(abundance, tips, trait, env, coords, n_null = 9, internal = TRUE)
  }
  expect_equal(stats_of(env[o], coords[o, ]), stats_of(env, coords))
  expect_equal(stats_of(env, as.data.frame(coords)[o, ]), stats_of(env, coords))
  # coordinates without names are taken in the order of `comm`
  expect_equal(stats_of(env, unname(coords)), stats_of(env, coords))
  expect_error(stats_of(stats::setNames(env, rev(letters)[1:15]), coords), "different names")

  same <- function(f) {
    run <- function(xy) {
      set.seed(1)
      f(xy)
    }
    expect_equal(run(coords[o, ]), run(coords))
  }
  same(function(xy) pcps_test(abundance, tips, env, n_perm = 5, null = "variogram",
                              coords = xy)$tests)
  same(function(xy) phylo_beta_test(abundance, tips, env, n_perm = 5, null = "variogram",
                                    coords = xy)$p_site)
  same(function(xy) node_test(abundance, node_contrasts(tips), env, n_perm = 5,
                              null = "variogram", coords = xy)$nodes)
  same(function(xy) unclass(neutral_correlograms(abundance, xy, n_perm = 5, n_classes = 4)))
  skip_if_not_installed("adespatial")
  same(function(xy) trait_partition(abundance, trait, env, stats::runif(15), n_perm = 5,
                                    shared_null = "msr", coords = xy)$fractions)
})

test_that("coordinates are matched to a data frame, and a wrong number of rows still stops", {
  comm_df <- data.frame(a = c(3, 1, 2, 4, 1), b = c(1, 2, 5, 1, 2),
                        c = c(2, 0, 1, 3, 6), row.names = paste0("s", 1:5))
  coords <- matrix(c(1, 2, 3, 4, 5, 2, 1, 4, 3, 5), 5, dimnames = list(paste0("s", 1:5), NULL))
  o <- c(4, 2, 5, 1, 3)
  expect_identical(match_coords(coords[o, ], comm_df), coords)
  # a data frame without row names is taken by position; one that was filtered or reordered
  # keeps the numbers of its rows, which are names and do not agree with those of `comm`
  plain <- as.data.frame(unname(coords))
  expect_equal(unname(match_coords(plain, comm_df)), unname(coords))
  expect_error(match_coords(plain[o, ], comm_df), "different names")
  expect_error(check_env(plain[o, ], as.matrix(comm_df)), "different names")
  expect_error(neutral_correlograms(comm_df, coords[-1, ], n_perm = 1),
               "`coords` has 4 rows and `comm` has 5 sites")
})

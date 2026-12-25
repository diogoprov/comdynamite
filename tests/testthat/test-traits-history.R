test_that("node values do not change the tips nor the other traits", {
  set.seed(1)
  tree <- ape::rcoal(8)
  set.seed(2)
  plain <- trait_bm(tree, 0.6)
  set.seed(2)
  with_nodes <- trait_bm(tree, 0.6, nodes = TRUE)
  expect_identical(as.vector(with_nodes), as.vector(plain))
  expect_named(attr(with_nodes, "nodes"), as.character(9:15))
  expect_identical(attr(with_nodes, "nodes")[["9"]], 0)
  set.seed(3)
  a <- species_traits(tree, 0.6, sigma_signal = TRUE)
  set.seed(3)
  b <- species_traits(tree, 0.6, sigma_signal = TRUE, nodes = TRUE)
  expect_length(attr(b, "nodes"), 7)
  attr(b, "nodes") <- NULL
  expect_identical(b, a)
  expect_error(species_traits(5, nodes = TRUE), "needs a tree")
  expect_error(species_traits(tree, uniform_optima = TRUE, nodes = TRUE), "needs a tree")
})

test_that("node values have the joint distribution of Brownian motion", {
  # a node with two tips at distance 1 each, its own branch of length 1 from the root:
  # the node is N(0, 1) and each tip N(node, 1); with lambda = 0.5 the node is N(0, 0.5)
  skip_on_cran() # slow
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  set.seed(4)
  draws <- t(replicate(4000, {
    x <- trait_bm(tree, 1, nodes = TRUE)
    c(x, attr(x, "nodes")[["5"]])
  }))
  expect_equal(var(draws[, 4]), 1, tolerance = 0.08)
  expect_equal(cov(draws[, 1], draws[, 4]), 1, tolerance = 0.08)
  expect_equal(var(draws[, 1] - draws[, 4]), 1, tolerance = 0.08)
  expect_equal(cor(draws[, 3], draws[, 4]), 0, tolerance = 0.05)
  half <- replicate(4000, attr(trait_bm(tree, 0.5, nodes = TRUE), "nodes")[["5"]])
  expect_equal(var(half), 0.5, tolerance = 0.08)
  expect_true(all(attr(trait_bm(tree, 0, nodes = TRUE), "nodes") == 0))
})

test_that("trait_ou keeps the values at the nodes it walked through", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  set.seed(5)
  x <- trait_ou(tree, n_traits = 2, root = 3)
  expect_identical(dim(attr(x, "nodes")), c(2L, 2L))
  expect_identical(unname(attr(x, "nodes")["4", ]), c(3, 3))
  expect_identical(rownames(attr(x, "nodes")), c("4", "5"))
  set.seed(5)
  nodeless <- trait_ou(tree, n_traits = 2, root = 3)
  attr(nodeless, "nodes") <- NULL
  set.seed(5)
  expect_identical(unclass(trait_ou(tree, n_traits = 2, root = 3))[, ], nodeless[, ])
})

test_that("trait_mk gives a history in the format of phytools", {
  set.seed(6)
  tree <- ape::rcoal(12)
  h <- trait_mk(tree, q = 2, states = c("x", "y", "z"), root_state = "x")
  expect_s3_class(h, c("simmap", "phylo"))
  expect_equal(unname(rowSums(h$mapped.edge)), h$edge.length)
  expect_equal(vapply(h$maps, sum, numeric(1)), h$edge.length)
  expect_named(dimnames(h$mapped.edge), c("", "state"))
  expect_identical(h$node.states[h$edge[, 1] == 13, 1][1], "x")
  ends <- vapply(h$maps, function(m) names(m)[length(m)], character(1))
  expect_identical(unname(h$states[h$tip.label]), unname(ends[match(1:12, h$edge[, 2])]))
  expect_identical(unname(ends), h$node.states[, 2])
  skip_if_not_installed("phytools")
  expect_identical(sum(phytools::countSimmap(h)$N), sum(vapply(h$maps, length, integer(1L)) - 1L))
})

test_that("trait_mk follows the rates and checks its arguments", {
  tree <- ape::read.tree(text = "(a:1,b:1);")
  set.seed(7)
  changes <- replicate(3000, length(trait_mk(tree, q = 0.7, root_state = "0")$maps[[1]]) - 1)
  # with two states and equal rates, changes along a branch of length 1 are Poisson(0.7)
  expect_equal(mean(changes), 0.7, tolerance = 0.06)
  q <- matrix(c(0, 0, 1, 0), 2, dimnames = list(c("a", "b"), c("a", "b")))
  absorbing <- trait_mk(tree, q, root_state = "b")
  expect_true(all(absorbing$states == "b"))
  expect_error(trait_mk(tree, matrix(1, 2, 2)), "same state names")
  expect_error(trait_mk(tree, -1), "`q`")
  expect_error(trait_mk(tree, 1, root_state = "w"), "one of the states")
  expect_true(trait_mk(tree, 1)$states[[1]] %in% c("0", "1"))
  three <- matrix(1, 3, 3, dimnames = list(letters[1:3], letters[1:3]))
  expect_true(all(trait_mk(tree, three * 5)$states %in% letters[1:3]))
})

test_that("tip_history_metrics follows its definitions on a known history", {
  # root 5 -> node 6 (edge 1.0) -> tips a (0.5), b (0.5); root -> tip c (1.5)
  h <- ape::read.tree(text = "((a:0.5,b:0.5):1,c:1.5);")
  h <- ape::reorder.phylo(h, "cladewise")
  e <- paste(h$edge[, 1], h$edge[, 2])
  maps <- list("4 5" = c(x = 0.4, y = 0.6),
               "5 1" = stats::setNames(c(0.2, 0.1, 0.2), c("y", "x", "y")),
               "5 2" = c(y = 0.5), "4 3" = c(x = 1.5))
  h$maps <- unname(maps[e])
  class(h) <- c("simmap", "phylo")
  m <- tip_history_metrics(h)
  # tip a: state y; nodes 5 (y) and 4 (x)
  expect_identical(m["a", "transitions"], 1L)
  expect_identical(m["a", "total_nodes"], 2L)
  expect_equal(m["a", "prop_transitions"], 0.5)
  expect_equal(m["a", "last_transition_time"], 0.5 + 1)
  expect_equal(m["a", "stasis_time"], 0.6)
  expect_identical(m["a", "changes"], 3L)
  expect_equal(m["a", "time_since_change"], 0.2)
  # tip b: y all along its edge, then y back to 0.4 on the edge below
  expect_equal(m["b", "time_since_change"], 0.5 + 0.6)
  expect_identical(m["b", "changes"], 1L)
  # tip c: x since the root, one node (the root), nothing changed
  expect_equal(unlist(m["c", ]), c(transitions = 0, total_nodes = 1, prop_transitions = 0,
                                   last_transition_time = 1.5, stasis_time = 1.5, changes = 0,
                                   time_since_change = 1.5))
  expect_error(tip_history_metrics(ape::rcoal(3)), "simmap")
})

test_that("trait_mk() stops on negative or missing rates", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  q <- matrix(c(0, -1, 1, 0), 2, dimnames = list(c("x", "y"), c("x", "y")))
  expect_error(trait_mk(tree, q = q), "rates in `q` must be zero or more")
  q[1, 2] <- NA
  expect_error(trait_mk(tree, q = q), "rates in `q` must be zero or more")
})

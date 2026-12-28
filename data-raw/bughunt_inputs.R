# ⚙️ Bug hunt, lanes 3 and 5 (plan in dev/estrategia-bugs.md): names, order, degenerate inputs
# =================================================================================================
# Purpose: look for analysis functions that (lane 3) take an argument by position when it has
#   names that say otherwise, and (lane 5) answer a degenerate input with an internal R error
#   or with a number that means nothing.
# Inputs: the package data (daphniids, anurans, livingston2017) where they fit. The rest is
#   small simulated input, drawn here with a fixed seed: the object of the test is the code of
#   the package, so no result of this script is about nature.
# Output: a table in the console and data-raw/bughunt_inputs.rds (one row per case).
# Lane 3: one argument is shuffled (or renamed, or given another class) and the call repeated
#   with the same seed. Verdicts: "same"; "error" (a message of the package); "differs,
#   warned"; "DIFFERS" (silently, a defect unless the help says the order given is used);
#   "INTERNAL" (an error raised by R itself, not by a check of the package).
# Lane 5: one degenerate input. Verdicts: "value"; "NA" (some NA or NaN in the result);
#   "error"; "INTERNAL"; "WRONG" (a value that the case knows to be wrong).
# The column `expected` is "ok" or the letter of the finding in the report (A, B, C), so a
#   later run shows what changed: a row whose verdict is bad and whose `expected` is "ok" is new.
# Run from the root of the package: Rscript data-raw/bughunt_inputs.R [section]

# ⚙️ Settings ----
# =================================================================================================
only <- commandArgs(TRUE)       # letters of the sections to run; none runs all
n_perm <- 19L                   # permutations: p-values are not compared, so few are enough
tol <- 1e-8                     # relative tolerance for "same": sums in another order differ
Sys.setenv(OMP_NUM_THREADS = "1", LANGUAGE = "en")  # messages of R in English, to classify them

suppressMessages(pkgload::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")

# 0. Harness ----
# =================================================================================================
results <- list()
record <- function(lane, fun, arg, case, verdict, detail = "", expected = "ok") {
  results[[length(results) + 1]] <<- data.frame(
    lane = lane, fun = fun, arg = arg, case = case, verdict = verdict, expected = expected,
    detail = substr(gsub("\\s+", " ", detail), 1, 160))
}

# the value or the error of f(), with the warnings, after set.seed(seed)
attempt <- function(f, seed = 1) {
  warned <- character()
  set.seed(seed)
  value <- withCallingHandlers(
    tryCatch(f(), error = function(e) e),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage"))
  list(value = value, warned = warned)
}

# An error is internal when R raised it, not a check of the package. The package stops with
# call. = FALSE, so an error that carries a call came from somewhere else; match.arg() is the
# exception, and its message names the argument.
internal_words <- paste(
  "object .* not found", "could not find function", "subscript out of bounds",
      "missing value where", "non-conformable",
  "argument is of length zero", "undefined columns", "incorrect number of", "non-numeric argument",
  "operator is invalid", "replacement has", "infinite or missing values", "NA/NaN/Inf in",
  "arguments imply differing", "invalid 'type'", "must be of length", "not a multiple",
  "cannot open", "is not TRUE", "dims .* do not match", "subscript", "invalid argument",
  "0 \\(non-NA\\) cases", "contrasts can be applied", "need finite", "'x' must be", sep = "|")
is_internal <- function(e) {
  msg <- conditionMessage(e)
  if (grepl("should be one of|must be one of", msg)) return(FALSE)
  !is.null(conditionCall(e)) || grepl(internal_words, msg)
}
error_verdict <- function(e) if (is_internal(e)) "INTERNAL" else "error"
error_text <- function(e) {
  paste0(conditionMessage(e), if (!is.null(conditionCall(e))) {
    paste0(" [in ", paste(deparse(conditionCall(e))[1], collapse = ""), "]")
  })
}

# Lane 3. `base` and `variant` are functions without arguments; `pick` takes from each result
# what must not change (and puts sites or species back in one order when the output follows
# the order of the input).
order_case <- function(fun, arg, case, base, variant, pick = identity, expected = "ok",
                       seed = 1) {
  a <- attempt(base, seed)
  if (inherits(a$value, "error")) {
    return(record(3, fun, arg, case, "SCRIPT", paste("base call:", error_text(a$value)),
                  expected))
  }
  b <- attempt(variant, seed)
  if (inherits(b$value, "error")) {
    return(record(3, fun, arg, case, error_verdict(b$value), error_text(b$value), expected))
  }
  pa <- tryCatch(pick(a$value), error = function(e) e)
  pb <- tryCatch(pick(b$value), error = function(e) e)
  if (inherits(pa, "error") || inherits(pb, "error")) {
    return(record(3, fun, arg, case, "SCRIPT", "pick() failed", expected))
  }
  equal <- all.equal(pa, pb, tolerance = tol, check.attributes = FALSE)
  if (isTRUE(equal)) return(record(3, fun, arg, case, "same", "", expected))
  new_warning <- setdiff(b$warned, a$warned)
  if (length(new_warning) > 0) {
    return(record(3, fun, arg, case, "differs, warned", new_warning[1], expected))
  }
  record(3, fun, arg, case, "DIFFERS", paste(equal, collapse = "; "), expected)
}

# Lane 5. `f` makes the call; `wrong`, when given, takes the value and returns TRUE when it is
# a number that the case knows to be wrong.
degenerate_case <- function(fun, arg, case, f, wrong = NULL, expected = "ok", seed = 1) {
  a <- attempt(f, seed)
  v <- a$value
  if (inherits(v, "error")) {
    return(record(5, fun, arg, case, error_verdict(v), error_text(v), expected))
  }
  if (!is.null(wrong) && isTRUE(tryCatch(wrong(v), error = function(e) FALSE))) {
    return(record(5, fun, arg, case, "WRONG", paste(a$warned, collapse = " | "), expected))
  }
  numbers <- tryCatch(unlist(rapply(list(unclass(v)), function(x) x, classes = "numeric",
                                    how = "unlist")), error = function(e) numeric())
  verdict <- if (length(numbers) > 0 && anyNA(numbers)) "NA" else "value"
  record(5, fun, arg, case, verdict, paste(a$warned, collapse = " | "), expected)
}
section <- function(letter) length(only) == 0 || letter %in% only

# Shared small input (simulated, see the header): 12 sites and 8 species whose names are not
# in alphabetical order, so that sorting by name is not the identity.
set.seed(20261228)
n_site <- 12
n_sp <- 8
sites <- paste0("s", sample(100:999, n_site))
species <- paste0("sp", sample(10:99, n_sp))
tree <- ape::rcoal(n_sp, tip.label = species)
# the same tree with its tips and its edges numbered in another order
reorder_tree <- function(tr) {
  ape::read.tree(text = ape::write.tree(ape::rotateConstr(tr, rev(tr$tip.label))))
}
tree_shuffled <- reorder_tree(tree)
cherry <- tree$tip.label[tree$edge[tree$edge[, 1] == which(tabulate(
  tree$edge[tree$edge[, 2] <= n_sp, 1]) == 2)[1], 2]]  # two sister tips
comm <- matrix(stats::rpois(n_site * n_sp, 3), n_site, n_sp, dimnames = list(sites, species))
comm[cbind(seq_len(n_site), sample(n_sp, n_site, replace = TRUE))] <- 5  # no empty site
env <- stats::setNames(stats::rnorm(n_site), sites)
env2 <- matrix(stats::rnorm(n_site * 2), n_site, 2, dimnames = list(sites, c("e1", "e2")))
coords <- matrix(stats::runif(n_site * 2), n_site, 2, dimnames = list(sites, c("x", "y")))
trait <- stats::setNames(stats::rnorm(n_sp), species)
p_site <- sample(n_site)        # one fixed shuffle of sites
p_sp <- sample(n_sp)            # and one of species
# one small simulation with recorded steps, for the functions that take an `mc_sim`
land <- landscape_grid(4)
sim <- simulate_metacommunity(land, species_traits(tree), competition_matrix(tree, "none"),
                              n_steps = 60, record_steps = seq(20, 60, 10))
series <- sim$history
dimnames(series)[[1]] <- paste0("s", sample(100:999, 16))  # site names out of order
sites16 <- dimnames(series)[[1]]
steps <- dimnames(series)[[3]]
p16 <- sample(16)
# individuals measured in that simulation, with a second trait and rows in a known order
ind <- sample_individuals(sim, n = 6, intraspecific_sd = 2, local_adaptation = 0.5)
ind$trait2 <- ind$trait * 0.3 + stats::rnorm(nrow(ind))
ind$trait3 <- ind$trait * -0.2 + stats::rnorm(nrow(ind))
# an order-free fingerprint of the numbers of a result
fingerprint <- function(r) {
  if (inherits(r, "ggplot")) {
    # positions only: group and panel numbers follow the order of appearance in the data
    r <- lapply(ggplot2::ggplot_build(r)$data, function(l) {
      as.list(l[intersect(names(l), c("x", "y", "xend", "yend", "ymin", "ymax", "label"))])
    })
  }
  v <- unlist(rapply(list(unclass(r)), as.numeric, classes = c("numeric", "integer"),
                     how = "unlist"))
  sort(signif(v[is.finite(v)], 7))
}

# A. Phylogenetic structure of communities ----
# =================================================================================================
# node_test(), pcps_test(), pcc_test(), phylo_beta(), phylo_beta_test(), phylo_vector(),
# trait_partition(), node_contrasts(), biogeography_matrix(), phylo_eigenvectors()
if (section("A")) {
  nodes <- node_contrasts(tree)
  bio <- matrix(rep(c(1, -1, 0), each = 4), n_site, 1, dimnames = list(sites, "event"))
  unnamed <- function(x) {
    if (is.matrix(x)) rownames(x) <- NULL else names(x) <- NULL
    x
  }
  pick_node <- function(r) r$nodes[order(r$nodes$node), c("r2", "statistic")]
  # the functions that take comm, a tree (or contrasts) and env
  calls <- list(
    node_test = function(comm, tree, env, ...) node_test(comm, node_contrasts(tree), env,
                                                         n_perm = n_perm, ...),
    pcps_test = function(comm, tree, env, ...) pcps_test(comm, tree, env, n_perm = n_perm, ...),
    pcc_test = function(comm, tree, env, ...) pcc_test(comm, tree, env, n_perm = n_perm, ...),
    phylo_beta_test = function(comm, tree, env, ...) phylo_beta_test(comm, tree, env,
                                                                    n_perm = n_perm, ...),
    phylo_vector = function(comm, tree, env, ...) phylo_vector(comm, tree, env, n_perm = n_perm,
                                                              n_sim = 50, ...))
  picks <- list(
    node_test = function(r) sort(r$nodes$r2),
    pcps_test = function(r) r$tests[, c("r2", "statistic")],
    pcc_test = function(r) c(r$r2_mean, r$statistic),
    phylo_beta_test = function(r) c(r$r2_adjusted, r$statistic),
    phylo_vector = function(r) r$correlation)
  for (f in names(calls)) {
    g <- calls[[f]]
    base <- function() g(comm, tree, env)
    order_case(f, "comm", "species shuffled", base, function() g(comm[, p_sp], tree, env),
               picks[[f]])
    order_case(f, "comm", "sites shuffled, env in the old order (names say so)", base,
               function() g(comm[p_site, ], tree, env), picks[[f]])
    order_case(f, "env", "shuffled, with names", base, function() g(comm, tree, env[p_site]),
               picks[[f]])
    order_case(f, "env", "shuffled one-column matrix with row names", base,
               function() g(comm, tree, as.matrix(env)[p_site, , drop = FALSE]), picks[[f]])
    order_case(f, "env", "data frame instead of vector", base,
               function() g(comm, tree, data.frame(env = env)), picks[[f]])
    order_case(f, "tree", "tips in another order", base, function() g(comm, tree_shuffled, env),
               picks[[f]])
    order_case(f, "comm", "data frame", base, function() g(as.data.frame(comm), tree, env),
               picks[[f]])
    order_case(f, "comm", "integer instead of double", base,
               function() g(matrix(as.integer(comm), n_site, dimnames = dimnames(comm)), tree,
                            env), picks[[f]])
    order_case(f, "env", "names of sites that differ", base,
               function() g(comm, tree, stats::setNames(env, paste0("z", seq_len(n_site)))),
               picks[[f]])
    order_case(f, "comm", "site names repeated", base, function() {
      x <- comm
      rownames(x)[2] <- rownames(x)[1]
      g(x, tree, env)
    }, picks[[f]])
    order_case(f, "comm", "species names repeated", base, function() {
      x <- comm
      colnames(x)[2] <- colnames(x)[1]
      g(x, tree, env)
    }, picks[[f]])
    order_case(f, "comm", "no species names", base, function() g(unname(comm), tree, unname(env)),
               picks[[f]])
    if (requireNamespace("tibble", quietly = TRUE)) {
      order_case(f, "comm", "tibble (no row names), env without names", base,
                 function() g(tibble::as_tibble(comm), tree, unname(env)), picks[[f]])
    }
    # lane 5
    degenerate_case(f, "comm", "one species", function() g(comm[, 1, drop = FALSE], tree, env))
    degenerate_case(f, "comm", "two species", function() g(comm[, 1:2], tree, env))
    degenerate_case(f, "comm", "one site", function() g(comm[1, , drop = FALSE], tree, env[1]))
    degenerate_case(f, "comm", "two sites", function() g(comm[1:2, ], tree, env[1:2]))
    degenerate_case(f, "comm", "three sites", function() g(comm[1:3, ], tree, env[1:3]))
    degenerate_case(f, "comm", "an empty site", function() {
      x <- comm
      x[1, ] <- 0
      g(x, tree, env)
    })
    degenerate_case(f, "comm", "an absent species", function() {
      x <- comm
      x[, 1] <- 0
      g(x, tree, env)
    })
    degenerate_case(f, "comm", "NA", function() {
      x <- comm
      x[1, 1] <- NA
      g(x, tree, env)
    })
    degenerate_case(f, "comm", "zero rows", function() g(comm[0, ], tree, env[0]))
    degenerate_case(f, "comm", "character matrix", function() {
      g(matrix(as.character(comm), n_site, dimnames = dimnames(comm)), tree, env)
    })
    degenerate_case(f, "comm", "all sites alike", function() {
      g(comm[rep(1, n_site), ], tree, unname(env))
    })
    degenerate_case(f, "env", "constant", function() g(comm, tree, env * 0 + 1))
    degenerate_case(f, "env", "NA", function() g(comm, tree, replace(env, 1, NA)))
    degenerate_case(f, "env", "factor", function() {
      g(comm, tree, factor(rep(c("a", "b"), n_site / 2)))
    })
    degenerate_case(f, "env", "character", function() g(comm, tree, rep(c("a", "b"), n_site / 2)))
    degenerate_case(f, "env", "logical", function() g(comm, tree, env > 0))
    degenerate_case(f, "env", "as many predictors as sites", function() {
      g(comm, tree, matrix(stats::rnorm(n_site * n_site), n_site))
    })
    degenerate_case(f, "tree", "no branch lengths", function() {
      g(comm, replace(tree, "edge.length", list(NULL)), env)
    })
    degenerate_case(f, "tree", "polytomy", function() {
      g(comm, ape::di2multi(replace(tree, "edge.length",
                                    list(replace(tree$edge.length,
                                                 which(tree$edge[, 2] > n_sp)[1:2], 0)))), env)
    })
    degenerate_case(f, "tree", "not ultrametric", function() {
      g(comm, replace(tree, "edge.length", list(tree$edge.length * seq_len(nrow(tree$edge)))),
        env)
    })
    degenerate_case(f, "tree", "zero-length branches", function() {
      g(comm, replace(tree, "edge.length", list(tree$edge.length * 0)), env)
    })
    degenerate_case(f, "tree", "more tips than species in comm", function() {
      g(comm[, -1], tree, env)
    })
    degenerate_case(f, "tree", "node labels and a root edge", function() {
      t2 <- tree
      t2$node.label <- paste0("n", seq_len(t2$Nnode))
      t2$root.edge <- 1
      g(comm, t2, env)
    })
  }
}

# B. Other arguments of the same family ----
# =================================================================================================
# nodes, biogeography, site and area permutations, surrogates, trait_partition(), mc_data(),
# phylo_beta(), biogeography_matrix(), rigid and patch permutations, plots that take the tree
if (section("B")) {
  nodes <- node_contrasts(tree)
  bio <- matrix(rep(c(1, -1, 0), each = 4), n_site, 1, dimnames = list(sites, "event"))
  pick_bio <- function(r) c(r$nodes$r2, r$biogeography$semipartial)
  base <- function() node_test(comm, nodes, env, biogeography = bio, n_perm = n_perm)
  order_case("node_test", "nodes", "rows shuffled", base, function() {
    node_test(comm, nodes[p_sp, ], env, biogeography = bio, n_perm = n_perm)
  }, pick_bio)
  order_case("node_test", "nodes", "no row names", base, function() {
    node_test(comm, unname(nodes), env, biogeography = bio, n_perm = n_perm)
  }, pick_bio)
  order_case("node_test", "biogeography", "rows shuffled, with names", base, function() {
    node_test(comm, nodes, env, biogeography = bio[p_site, , drop = FALSE], n_perm = n_perm)
  }, pick_bio)
  order_case("node_test", "biogeography", "data frame, shuffled", base, function() {
    node_test(comm, nodes, env, biogeography = as.data.frame(bio)[p_site, , drop = FALSE],
              n_perm = n_perm)
  }, pick_bio)
  order_case("node_test", "biogeography", "named vector, shuffled", base, function() {
    node_test(comm, nodes, env, biogeography = bio[p_site, 1], n_perm = n_perm)
  }, pick_bio)
  order_case("node_test", "biogeography", "site names that differ", base, function() {
    node_test(comm, nodes, env, biogeography = unname(bio)[p_site, , drop = FALSE] |>
                `rownames<-`(paste0("q", 1:n_site)), n_perm = n_perm)
  }, pick_bio)
  degenerate_case("node_test", "biogeography", "values other than 1, -1, 0", function() {
    node_test(comm, nodes, env, biogeography = bio * 2, n_perm = n_perm)
  })
  degenerate_case("node_test", "biogeography", "all zero", function() {
    node_test(comm, nodes, env, biogeography = bio * 0, n_perm = n_perm)
  })
  degenerate_case("node_test", "biogeography", "one side only", function() {
    node_test(comm, nodes, env, biogeography = abs(bio), n_perm = n_perm)
  })
  degenerate_case("node_test", "biogeography", "NA", function() {
    node_test(comm, nodes, env, biogeography = replace(bio, 1, NA), n_perm = n_perm)
  })
  degenerate_case("node_test", "biogeography", "factor", function() {
    node_test(comm, nodes, env, biogeography = factor(bio), n_perm = n_perm)
  })
  degenerate_case("node_test", "biogeography", "collinear with env", function() {
    node_test(comm, nodes, bio[, 1] + 0, biogeography = bio, n_perm = n_perm)
  })

  # permutations of sites named by site: the columns say which site each position is
  perms <- t(replicate(n_perm, sample.int(n_site)))
  colnames(perms) <- sites
  for (f in c("node_test", "pcps_test", "pcc_test", "phylo_beta_test", "phylo_vector")) {
    g <- switch(f,
                node_test = function(comm, env, sp) node_test(comm, nodes, env, n_perm = n_perm,
                                                              site_permutations = sp)$nodes$p_site,
                pcps_test = function(comm, env, sp) pcps_test(comm, tree, env, n_perm = n_perm,
                                                              site_permutations = sp)$tests$p_site,
                pcc_test = function(comm, env, sp) pcc_test(comm, tree, env, n_perm = n_perm,
                                                            site_permutations = sp)$p_site,
                phylo_beta_test = function(comm, env, sp) {
                  phylo_beta_test(comm, tree, env, n_perm = n_perm, site_permutations = sp)$p_site
                },
                phylo_vector = function(comm, env, sp) {
                  phylo_vector(comm, tree, env, n_perm = n_perm, n_sim = 50,
                               site_permutations = sp)$p_site
                })
    # the same permutations written for the sites in another order: position k of the new
    # row is the site p_site[k], and holds the new position of the site it receives
    moved <- t(apply(perms, 1, function(row) match(row[p_site], p_site)))
    order_case(f, "site_permutations", "sites of comm, env and permutations reordered together",
               function() g(comm, env, perms),
               function() g(comm[p_site, ], env[p_site], moved))
    degenerate_case(f, "site_permutations", "not permutations (a repeated index)",
                    function() g(comm, env, replace(perms, 1, perms[1, 2])))
    degenerate_case(f, "site_permutations", "a vector, one permutation",
                    function() g(comm, env, perms[1, ]))
    degenerate_case(f, "site_permutations", "zero rows", function() g(comm, env, perms[0, ]))
    degenerate_case(f, "site_permutations", "double instead of integer",
                    function() g(comm, env, perms + 0))
    degenerate_case(f, "site_permutations", "data frame",
                    function() g(comm, env, as.data.frame(perms)))
  }

  # surrogates of env as null model: a list in the order of the sites given
  sur <- attempt(function() env_surrogates(env, coords, n = n_perm))$value
  for (f in c("node_test", "pcps_test", "phylo_beta_test")) {
    g <- switch(f,
                node_test = function(comm, env, null, coords = NULL) {
                  node_test(comm, nodes, env, n_perm = n_perm, null = null,
                            coords = coords)$nodes$p_site
                },
                pcps_test = function(comm, env, null, coords = NULL) {
                  pcps_test(comm, tree, env, n_perm = n_perm, null = null,
                            coords = coords)$tests$p_site
                },
                phylo_beta_test = function(comm, env, null, coords = NULL) {
                  phylo_beta_test(comm, tree, env, n_perm = n_perm, null = null,
                                  coords = coords)$p_site
                })
    order_case(f, "null", "list of surrogates: comm and env reordered, surrogates not",
               function() g(comm, env, sur), function() g(comm[p_site, ], env[p_site], sur))
    order_case(f, "coords", "shuffled, with names (null = 'variogram')",
               function() g(comm, env, "variogram", coords),
               function() g(comm, env, "variogram", coords[p_site, ]))
    order_case(f, "coords", "data frame, shuffled",
               function() g(comm, env, "variogram", coords),
               function() g(comm, env, "variogram", as.data.frame(coords)[p_site, ]))
    degenerate_case(f, "coords", "two sites at the same place", function() {
      g(comm, env, "variogram", replace(coords, cbind(2, 1:2), coords[1, ]))
    })
    degenerate_case(f, "coords", "all sites on a line", function() {
      g(comm, env, "variogram", cbind(coords[, 1], 0))
    })
    degenerate_case(f, "coords", "one column", function() {
      g(comm, env, "variogram", coords[, 1, drop = FALSE])
    })
    degenerate_case(f, "coords", "missing", function() g(comm, env, "variogram"))
    degenerate_case(f, "null", "surrogates with another number of rows", function() {
      g(comm, env, lapply(sur, function(s) s[-1, , drop = FALSE]))
    })
  }

  # trait_partition()
  space <- coords
  tp <- function(comm, traits, env, space, ...) {
    trait_partition(comm, traits, env, space, n_perm = n_perm, ...)
  }
  pick_tp <- function(r) r$fractions[, c("r2", "statistic")]
  base <- function() tp(comm, trait, env, space)
  order_case("trait_partition", "traits", "shuffled, with names", base,
             function() tp(comm, trait[p_sp], env, space), pick_tp)
  order_case("trait_partition", "traits", "one-column data frame, shuffled", base,
             function() tp(comm, data.frame(t = trait)[p_sp, , drop = FALSE], env, space), pick_tp)
  order_case("trait_partition", "traits", "no names", base,
             function() tp(comm, unname(trait), env, space), pick_tp)
  order_case("trait_partition", "comm", "species shuffled", base,
             function() tp(comm[, p_sp], trait, env, space), pick_tp)
  order_case("trait_partition", "comm", "sites shuffled", base,
             function() tp(comm[p_site, ], trait, env, space), pick_tp)
  order_case("trait_partition", "env", "shuffled, with names", base,
             function() tp(comm, trait, env[p_site], space), pick_tp)
  order_case("trait_partition", "space", "shuffled, with names", base,
             function() tp(comm, trait, env, space[p_site, ]), pick_tp)
  order_case("trait_partition", "space", "data frame, shuffled", base,
             function() tp(comm, trait, env, as.data.frame(space)[p_site, ]), pick_tp)
  degenerate_case("trait_partition", "traits", "constant", function() tp(comm, trait * 0, env,
      space))
  degenerate_case("trait_partition", "traits", "NA", function() {
    tp(comm, replace(trait, 1, NA), env, space)
  })
  degenerate_case("trait_partition", "traits", "factor", function() {
    tp(comm, stats::setNames(factor(rep(c("a", "b"), 4)), species), env, space)
  })
  degenerate_case("trait_partition", "traits", "names repeated", function() {
    tp(comm, stats::setNames(trait, species[c(1, 1:7)]), env, space)
  })
  degenerate_case("trait_partition", "comm", "one species", function() {
    tp(comm[, 1, drop = FALSE], trait, env, space)
  })
  degenerate_case("trait_partition", "comm", "two species", function() tp(comm[, 1:2], trait, env,
      space))
  degenerate_case("trait_partition", "comm", "four sites", function() {
    tp(comm[1:4, ], trait, env[1:4], space[1:4, ])
  })
  degenerate_case("trait_partition", "comm", "an empty site", function() {
    tp(replace(comm, cbind(1, 1:n_sp), 0), trait, env, space)
  })
  degenerate_case("trait_partition", "space", "equal to env", function() tp(comm, trait, env, env))
  degenerate_case("trait_partition", "component", "variance, one species per site", function() {
    x <- comm * 0
    x[cbind(1:n_site, rep(1:n_sp, length.out = n_site))] <- 1
    tp(x, trait, env, space, component = "variance")
  })

  # phylo_beta(), phylo_eigenvectors(), node_contrasts()
  pick_dist <- function(d) as.matrix(d)[sites, sites]
  order_case("phylo_beta", "comm", "species shuffled", function() phylo_beta(comm, tree),
             function() phylo_beta(comm[, p_sp], tree), pick_dist)
  order_case("phylo_beta", "comm", "sites shuffled", function() phylo_beta(comm, tree),
             function() phylo_beta(comm[p_site, ], tree), pick_dist)
  order_case("phylo_beta", "comm", "species names repeated", function() phylo_beta(comm, tree),
             function() phylo_beta(`colnames<-`(comm, species[c(1, 1:7)]), tree), pick_dist)
  degenerate_case("phylo_beta", "comm", "one site", function() phylo_beta(comm[1, , drop = FALSE],
      tree))
  degenerate_case("phylo_beta", "comm", "a vector", function() phylo_beta(comm[1, ], tree))
  degenerate_case("phylo_beta", "comm", "one species", function() phylo_beta(comm[, 1,
      drop = FALSE], tree))
  degenerate_case("phylo_beta", "tree", "no branch lengths", function() {
    phylo_beta(comm, replace(tree, "edge.length", list(NULL)))
  })
  degenerate_case("phylo_beta", "tree", "not a tree", function() phylo_beta(comm, "tree"))
  degenerate_case("phylo_eigenvectors", "tree", "two tips", function() {
    phylo_eigenvectors(ape::keep.tip(tree, species[1:2]))
  })
  degenerate_case("phylo_eigenvectors", "tree", "no branch lengths", function() {
    phylo_eigenvectors(replace(tree, "edge.length", list(NULL)))
  })
  degenerate_case("phylo_eigenvectors", "tree", "star tree", function() {
    phylo_eigenvectors(ape::stree(5))
  })
  degenerate_case("node_contrasts", "tree", "two tips", function() {
    node_contrasts(ape::keep.tip(tree, species[1:2]))
  })
  degenerate_case("node_contrasts", "tree", "unrooted",
      function() node_contrasts(ape::unroot(tree)))
  degenerate_case("node_contrasts", "tree", "branch_lengths = TRUE without lengths", function() {
    node_contrasts(replace(tree, "edge.length", list(NULL)), branch_lengths = TRUE)
  })
  degenerate_case("node_contrasts", "tree", "repeated tip labels", function() {
    node_contrasts(replace(tree, "tip.label", list(species[c(1, 1:7)])))
  })
  degenerate_case("node_contrasts", "tree", "singleton node", function() {
    node_contrasts(ape::read.tree(text = "(((a:1,b:1):1):1,c:3);"))
  })

  # biogeography_matrix(): area is a vector with one value per site
  area <- stats::setNames(rep(c("north", "south", NA), each = 4), sites)
  order_case("biogeography_matrix", "area", "names kept in the rows of the result",
             function() biogeography_matrix(area, min_sites = 0)[sites, ],
             function() biogeography_matrix(area[p_site], min_sites = 0)[sites, ])
  degenerate_case("biogeography_matrix", "area", "factor", function() {
    biogeography_matrix(factor(area), min_sites = 0)
  })
  degenerate_case("biogeography_matrix", "area", "one area", function() {
    biogeography_matrix(rep("a", 6), min_sites = 0)
  })
  degenerate_case("biogeography_matrix", "area", "all NA", function() {
    biogeography_matrix(rep(NA, 6), min_sites = 0)
  })
  degenerate_case("biogeography_matrix", "area", "numbers", function() {
    biogeography_matrix(rep(1:2, 3), min_sites = 0)
  })
  degenerate_case("biogeography_matrix", "area", "zero length", function() {
    biogeography_matrix(character(), min_sites = 0)
  })
  degenerate_case("biogeography_matrix", "area", "logical matrix, a site in two areas", function() {
    biogeography_matrix(cbind(a = c(TRUE, TRUE, FALSE), b = c(TRUE, FALSE, TRUE)), min_sites = 0)
  })
  degenerate_case("biogeography_matrix", "contrast", "an area that does not exist", function() {
    biogeography_matrix(area, contrast = list(e = list("north", "west")), min_sites = 0)
  })
  degenerate_case("biogeography_matrix", "contrast", "list without names", function() {
    biogeography_matrix(area, contrast = list(list("north", "south")), min_sites = 0)
  })

  # rigid_permutations() and patch_permutations(): coords in the order of biogeography (help)
  grid <- as.matrix(expand.grid(x = 1:6, y = 1:6))
  rownames(grid) <- paste0("g", sample(100:999, 36))
  bio_grid <- matrix(ifelse(grid[, 1] <= 2, 1, ifelse(grid[, 1] >= 5, -1, 0)), 36, 1,
                     dimnames = list(rownames(grid), "event"))
  shuffle36 <- sample(36)
  for (f in c("rigid_permutations", "patch_permutations")) {
    g <- get(f)
    # what must not change: the layouts of the event, as sets of site names per side
    layouts <- function(r) {
      b <- bio_grid[colnames(r[[1]]), 1]
      sort(unique(apply(r[[1]], 1, function(row) {
        paste(sort(colnames(r[[1]])[b[row] == 1]), collapse = " ")
      })))[1:3]
    }
    order_case(f, "coords", "rows shuffled, with names that say so (help: order given)",
               function() g(grid, bio_grid, n_perm = 200), function() g(grid[shuffle36, ],
                                                                       bio_grid, n_perm = 200),
               function(r) length(unique(apply(r[[1]], 1, paste, collapse = " "))))
    degenerate_case(f, "coords", "another number of rows", function() g(grid[-1, ], bio_grid))
    degenerate_case(f, "coords", "three columns", function() g(cbind(grid, 1), bio_grid))
    degenerate_case(f, "coords", "NA", function() g(replace(grid, 1, NA), bio_grid))
    degenerate_case(f, "coords", "all sites at one place", function() g(grid * 0, bio_grid))
    degenerate_case(f, "coords", "sites on a line", function() g(cbind(1:36, 0), bio_grid))
    degenerate_case(f, "biogeography", "event of one site", function() {
      g(grid, replace(bio_grid * 0, 1:2, c(1, -1)))
    })
    degenerate_case(f, "biogeography", "all zero", function() g(grid, bio_grid * 0))
    degenerate_case(f, "biogeography", "a vector", function() g(grid, bio_grid[, 1]))
    degenerate_case(f, "biogeography", "the whole landscape", function() {
      g(grid, replace(bio_grid, bio_grid == 0, 1))
    })
  }
  degenerate_case("torus_permutations", "side", "2", function() torus_permutations(2))
  degenerate_case("torus_permutations", "side", "c(2, 5)", function() torus_permutations(c(2, 5)))
  degenerate_case("torus_permutations", "side", "1", function() torus_permutations(1))
  degenerate_case("torus_permutations", "n_perm", "more than exist", function() {
    torus_permutations(3, n_perm = 1000)
  })

  # env_surrogates(): env and coords are parallel
  for (m in c("variogram", "parametric")) {
    es <- function(env, coords, ...) env_surrogates(env, coords, n = 5, method = m, ...)
    # each surrogate holds the values of env in another order: compare sorted values per site set
    order_case("env_surrogates", "coords", paste0("shuffled, with names (", m, ")"),
               function() es(env, coords), function() es(env, coords[p_site, ]),
               function(r) r[[1]][, 1])
    order_case("env_surrogates", "env", paste0("names kept in the result (", m, ")"),
               function() rownames(es(env2, coords)[[1]]), function() sites)
    degenerate_case("env_surrogates", "env", paste0("constant (", m, ")"),
                    function() es(env * 0, coords))
    degenerate_case("env_surrogates", "env", paste0("NA (", m, ")"),
                    function() es(replace(env, 1, NA), coords))
    degenerate_case("env_surrogates", "env", paste0("four sites (", m, ")"),
                    function() es(env[1:4], coords[1:4, ]))
    degenerate_case("env_surrogates", "env", paste0("factor (", m, ")"),
                    function() es(factor(rep(1:2, 6)), coords))
    degenerate_case("env_surrogates", "coords", paste0("duplicated sites (", m, ")"),
                    function() es(env, coords[rep(1:6, 2), ]))
    degenerate_case("env_surrogates", "coords", paste0("other number of rows (", m, ")"),
                    function() es(env, coords[-1, ]))
    degenerate_case("env_surrogates", "strata", paste0("shuffled named strata (", m, ")"),
                    function() es(env, coords, strata = rep(c("a", "b"), each = 6)))
    degenerate_case("env_surrogates", "strata", paste0("a stratum with NA (", m, ")"),
                    function() es(env, coords, strata = c(NA, rep(c("a", "b"), each = 6)[-1])))
    degenerate_case("env_surrogates", "strata", paste0("wrong length (", m, ")"),
                    function() es(env, coords, strata = c("a", "b")))
  }

  # mc_data(): the parts are put in the order of comm
  md <- function(...) mc_data(...)
  pick_md <- function(x) list(x$traits[species, , drop = FALSE], x$env[sites, , drop = FALSE],
                              x$coords[sites, ], unname(x$areas[match(sites, rownames(x$comm))]))
  area <- stats::setNames(rep(c("north", "south", "west"), each = 4), sites)
  base <- function() md(comm, tree, traits = trait, env = env, coords = coords, areas = area)
  order_case("mc_data", "traits", "shuffled, with names", base, function() {
    md(comm, tree, traits = trait[p_sp], env = env, coords = coords, areas = area)
  }, pick_md)
  order_case("mc_data", "env", "shuffled, with names", base, function() {
    md(comm, tree, traits = trait, env = env[p_site], coords = coords, areas = area)
  }, pick_md)
  order_case("mc_data", "coords", "shuffled, with names", base, function() {
    md(comm, tree, traits = trait, env = env, coords = coords[p_site, ], areas = area)
  }, pick_md)
  order_case("mc_data", "areas", "shuffled, with names", base, function() {
    md(comm, tree, traits = trait, env = env, coords = coords, areas = area[p_site])
  }, pick_md)
  order_case("mc_data", "areas", "factor with names, shuffled", base, function() {
    md(comm, tree, traits = trait, env = env, coords = coords,
       areas = stats::setNames(factor(area), sites)[p_site])
  }, function(x) lapply(pick_md(x), function(p) if (is.factor(p)) as.character(p) else p))
  series3 <- array(stats::rpois(n_site * n_sp * 3, 2), c(n_site, n_sp, 3),
                  dimnames = list(sites, species, paste0("t", 1:3)))
  order_case("mc_data", "series", "sites and species shuffled, with names",
             function() md(comm, series = series3)$series[sites, species, ],
             function() md(comm, series = series3[p_site, p_sp, ])$series[sites, species, ])
  order_case("mc_data", "env", "data frame with a factor column, shuffled", function() {
    md(comm, env = data.frame(e = env, f = letters[1:n_site], row.names = sites))$env[sites, "e"]
  }, function() {
    md(comm, env = data.frame(e = env, f = letters[1:n_site],
                              row.names = sites)[p_site, ])$env[sites, "e"]
  })
  degenerate_case("mc_data", "comm", "no species names", function() md(unname(comm)))
  degenerate_case("mc_data", "comm", "one site and one species", function() md(comm[1, 1,
      drop = FALSE]))
  degenerate_case("mc_data", "comm", "a vector", function() md(comm[1, ]))
  degenerate_case("mc_data", "traits", "species missing", function() md(comm, traits = trait[-1]))
  degenerate_case("mc_data", "traits", "no names", function() md(comm, traits = unname(trait)))
  degenerate_case("mc_data", "env", "wrong length", function() md(comm, env = env[-1]))
  degenerate_case("mc_data", "tree", "species missing from tree", function() {
    md(comm, ape::drop.tip(tree, species[1]))
  })
  degenerate_case("mc_data", "[", "subset to no site", function() base()[0, ])
  degenerate_case("mc_data", "[", "subset by names not present", function() base()["nope", ])
  degenerate_case("mc_data", "[", "one site, then summary()", function() summary(base()[1, ]))
  degenerate_case("mc_data", "[", "one species, then summary()", function() summary(base()[, 1]))

  # plots that take the result and, again, the inputs
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    pb <- attempt(function() phylo_beta_test(comm, tree, env, n_perm = n_perm))$value
    order_case("plot_phylo_beta", "comm", "sites shuffled after the test",
               function() attr(plot_phylo_beta(pb, comm, tree), "ordered"),
               function() attr(plot_phylo_beta(pb, comm[p_site, ], tree), "ordered"),
               function(m) m[order(rownames(m)), order(colnames(m))])
    order_case("plot_phylo_beta", "comm", "species shuffled after the test",
               function() attr(plot_phylo_beta(pb, comm, tree), "ordered"),
               function() attr(plot_phylo_beta(pb, comm[, p_sp], tree), "ordered"),
               function(m) m[order(rownames(m)), order(colnames(m))])
    order_case("plot_phylo_beta", "comm", "site order of the heatmap",
               function() rownames(attr(plot_phylo_beta(pb, comm, tree), "ordered")),
               function() rownames(attr(plot_phylo_beta(pb, comm[p_site, ], tree), "ordered")))
    nt <- attempt(function() node_test(comm, nodes, env, n_perm = n_perm))$value
    node_layer <- function(p) {
      d <- ggplot2::ggplot_build(p)$data
      sort(unlist(lapply(d, function(l) if ("label" %in% names(l)) paste(l$label, round(l$x, 6),
                                                                         round(l$y, 6)))))
    }
    order_case("plot_node_test", "tree", "tips in another order than the contrasts",
               function() plot_node_test(nt, tree),
               function() plot_node_test(nt, tree_shuffled),
               function(p) length(ggplot2::ggplot_build(p)$data))
    degenerate_case("plot_node_test", "tree", "another tree (other tips)", function() {
      plot_node_test(nt, ape::rcoal(n_sp))
    })
    degenerate_case("plot_node_test", "tree", "tree with fewer tips", function() {
      plot_node_test(nt, ape::drop.tip(tree, species[1]))
    })
    degenerate_case("plot_node_heatmap", "x", "no significant node, level tiny", function() {
      plot_node_heatmap(nt, level = 1e-9)
    })
    degenerate_case("plot_phylo_beta", "tree", "another tree", function() {
      plot_phylo_beta(pb, comm, ape::rcoal(n_sp))
    })
    degenerate_case("plot_phylo_beta", "axis", "beyond the axes", function() {
      plot_phylo_beta(pb, comm, tree, axis = 99)
    })
  }
}

# C. Summaries and time series ----
# =================================================================================================
# summary_stats(), neutral_correlograms(), temporal_null(), function_change(), persistence(),
# equilibrium_check(), observe_detection(), partner_turnover(), colonisation_history()
if (section("C")) {
  ss <- function(...) summary_stats(..., n_null = 9)
  base <- function() ss(comm, tree, trait, env, coords)
  order_case("summary_stats", "x", "species shuffled", base,
             function() ss(comm[, p_sp], tree, trait, env, coords))
  order_case("summary_stats", "x", "sites shuffled", base,
             function() ss(comm[p_site, ], tree, trait, env, coords))
  order_case("summary_stats", "trait", "shuffled, with names", base,
             function() ss(comm, tree, trait[p_sp], env, coords))
  order_case("summary_stats", "trait", "without names", base,
             function() ss(comm, tree, unname(trait)[p_sp], env, coords))
  order_case("summary_stats", "trait", "one-column data frame, shuffled", base,
             function() ss(comm, tree, data.frame(t = trait)[p_sp, , drop = FALSE], env, coords))
  order_case("summary_stats", "trait", "names repeated", base,
             function() ss(comm, tree, stats::setNames(trait, species[c(1, 1:7)]), env, coords))
  order_case("summary_stats", "trait", "a species missing", base,
             function() ss(comm, tree, trait[-1], env, coords))
  order_case("summary_stats", "env", "shuffled, with names", base,
             function() ss(comm, tree, trait, env[p_site], coords))
  order_case("summary_stats", "env", "one-column matrix, shuffled", base,
             function() ss(comm, tree, trait, as.matrix(env)[p_site, , drop = FALSE], coords))
  order_case("summary_stats", "coords", "data frame, shuffled", base,
             function() ss(comm, tree, trait, env, as.data.frame(coords)[p_site, ]))
  order_case("summary_stats", "tree", "tips in another order", base,
             function() ss(comm, tree_shuffled, trait, env, coords),
             function(v) v[!names(v) %in% c("ses_mpd", "ses_mntd")])  # these two shuffle species
  order_case("summary_stats", "x", "data frame", base,
             function() ss(as.data.frame(comm), tree, trait, env, coords))
  order_case("summary_stats", "x", "mc_data with parts in another order", base, function() {
    ss(mc_data(comm, tree, traits = data.frame(optimum = trait)[p_sp, , drop = FALSE],
               env = env[p_site], coords = coords[p_site, ]))
  })
  # baseline: the help asks for the same order; names that say otherwise
  base <- function() ss(series, baseline = series, temporal_pairs = "consecutive")
  pick_named <- function(v) v[order(names(v))]
  order_case("summary_stats", "baseline", "sites shuffled, with names (help: same order)", base,
             function() ss(series, baseline = series[p16, , ], temporal_pairs = "consecutive"),
             pick_named)
  order_case("summary_stats", "baseline", "species shuffled, with names (help: same order)", base,
             function() ss(series, baseline = series[, p_sp, ], temporal_pairs = "consecutive"),
             pick_named)
  order_case("summary_stats", "baseline", "steps shuffled, with names (help: same order)", base,
             function() ss(series, baseline = series[, , 5:1], temporal_pairs = "consecutive"),
             pick_named)
  order_case("summary_stats", "baseline", "other names of species", base, function() {
    b <- series
    dimnames(b)[[2]] <- paste0("x", 1:n_sp)
    ss(series, baseline = b, temporal_pairs = "consecutive")
  }, pick_named)
  order_case("summary_stats", "temporal_pairs", "steps by name or by position",
             function() unname(ss(series, temporal_pairs = cbind(1, 3))),
             function() unname(ss(series, temporal_pairs = cbind("step20", "step40"))))
  order_case("summary_stats", "x", "steps of the series reversed, pairs by name",
             function() ss(series, temporal_pairs = cbind("step20", "step40"))[-(1:21)],
             function() ss(series[, , 5:1], temporal_pairs = cbind("step20", "step40"))[-(1:21)],
             unname)
  degenerate_case("summary_stats", "x", "one species", function() ss(comm[, 1, drop = FALSE]))
  degenerate_case("summary_stats", "x", "two species", function() ss(comm[, 1:2], tree, trait))
  degenerate_case("summary_stats", "x", "one site", function() ss(comm[1, , drop = FALSE], tree))
  degenerate_case("summary_stats", "x", "two sites", function() {
    ss(comm[1:2, ], tree, trait, env[1:2], coords[1:2, ])
  })
  degenerate_case("summary_stats", "x", "all zero", function() ss(comm * 0, tree, trait, env))
  degenerate_case("summary_stats", "x", "an empty site and an absent species", function() {
    x <- comm
    x[1, ] <- 0
    x[, 2] <- 0
    ss(x, tree, trait, env, coords)
  })
  degenerate_case("summary_stats", "x", "NA", function() ss(replace(comm, 1, NA), tree))
  degenerate_case("summary_stats", "x", "negative", function() ss(replace(comm, 1, -1), tree))
  degenerate_case("summary_stats", "x", "character", function() {
    ss(matrix("a", 3, 3, dimnames = list(NULL, species[1:3])))
  })
  degenerate_case("summary_stats", "x", "no dimnames", function() ss(unname(comm)))
  degenerate_case("summary_stats", "x", "array with one step", function() {
    ss(series[, , 1, drop = FALSE], temporal_pairs = "consecutive")
  })
  degenerate_case("summary_stats", "x", "array without step names, trajectory", function() {
    ss(unname(series), trajectory = TRUE)
  })
  degenerate_case("summary_stats", "trait", "constant", function() ss(comm, tree, trait * 0, env))
  degenerate_case("summary_stats", "trait", "NA", function() {
    ss(comm, tree, replace(trait, 1, NA), env)
  })
  degenerate_case("summary_stats", "trait", "factor", function() {
    ss(comm, tree, stats::setNames(factor(letters[1:n_sp]), species), env)
  })
  degenerate_case("summary_stats", "env", "constant", function() ss(comm, tree, trait, env * 0))
  degenerate_case("summary_stats", "env", "NA", function() {
    ss(comm, tree, trait, replace(env, 1, NA))
  })
  degenerate_case("summary_stats", "env", "wrong length", function() ss(comm, tree, trait, env[-1]))
  degenerate_case("summary_stats", "coords", "all sites at one place", function() {
    ss(comm, tree, trait, env, coords * 0)
  })
  degenerate_case("summary_stats", "tree", "no branch lengths", function() {
    ss(comm, replace(tree, "edge.length", list(NULL)), trait)
  })
  degenerate_case("summary_stats", "tree", "polytomy (star)", function() {
    ss(comm, ape::stree(n_sp, tip.label = species) |> ape::compute.brlen(1), trait)
  })
  degenerate_case("summary_stats", "tree", "species missing from the tree", function() {
    ss(comm, ape::drop.tip(tree, species[1]), trait)
  })
  degenerate_case("summary_stats", "temporal_pairs", "a step that does not exist", function() {
    ss(series, temporal_pairs = cbind("step20", "step99"))
  })
  degenerate_case("summary_stats", "temporal_pairs", "position beyond the steps", function() {
    ss(series, temporal_pairs = cbind(1, 9))
  })
  degenerate_case("summary_stats", "internal", "TRUE with two species and two sites", function() {
    ss(comm[1:2, 1:2], internal = TRUE)
  })

  # neutral_correlograms(): coords was fixed; env and space are also one row per site
  nc <- function(...) neutral_correlograms(..., n_perm = 9)
  pick_nc <- function(r) list(r$observed$mantel[1], r$partition$r2, r$spatial$mantel[1])
  base <- function() nc(comm, coords, env = env)
  order_case("neutral_correlograms", "env", "shuffled, with names", base,
             function() nc(comm, coords, env = env[p_site]), pick_nc)
  order_case("neutral_correlograms", "env", "data frame, shuffled", base,
             function() nc(comm, coords, env = data.frame(e = env)[p_site, , drop = FALSE]),
             pick_nc)
  order_case("neutral_correlograms", "space", "shuffled, with names",
             function() nc(comm, coords, env = env, space = coords),
             function() nc(comm, coords, env = env, space = coords[p_site, ]), pick_nc)
  order_case("neutral_correlograms", "comm", "sites shuffled", base,
             function() nc(comm[p_site, ], coords, env = env), pick_nc)
  order_case("neutral_correlograms", "comm", "species shuffled", base,
             function() nc(comm[, p_sp], coords, env = env), pick_nc)
  order_case("neutral_correlograms", "comm", "tibble against data frame", base, function() {
    nc(tibble::as_tibble(comm), unname(coords), env = unname(env))
  }, pick_nc)
  degenerate_case("neutral_correlograms", "comm", "two species", function() nc(comm[, 1:2], coords))
  degenerate_case("neutral_correlograms", "comm", "three species, one absent", function() {
    nc(replace(comm[, 1:3], cbind(1:n_site, 1), 0), coords)
  })
  degenerate_case("neutral_correlograms", "comm", "a species with the same count everywhere",
                  function() nc(replace(comm, cbind(1:n_site, 1), 4), coords))
  degenerate_case("neutral_correlograms", "comm", "four sites", function() {
    nc(comm[1:4, ], coords[1:4, ])
  })
  degenerate_case("neutral_correlograms", "comm", "NA", function() nc(replace(comm, 1, NA), coords))
  degenerate_case("neutral_correlograms", "comm", "species without names", function() {
    nc(unname(comm), unname(coords))
  })
  degenerate_case("neutral_correlograms", "coords", "sites at the same place", function() {
    nc(comm, replace(coords, cbind(2, 1:2), coords[1, ]))
  })
  degenerate_case("neutral_correlograms", "coords", "one column", function() {
    nc(comm, coords[, 1, drop = FALSE])
  })
  degenerate_case("neutral_correlograms", "env", "constant", function() {
    nc(comm, coords, env = env * 0)
  })
  degenerate_case("neutral_correlograms", "env", "factor", function() {
    nc(comm, coords, env = factor(rep(1:2, 6)))
  })
  degenerate_case("neutral_correlograms", "env", "NA", function() {
    nc(comm, coords, env = replace(env, 1, NA))
  })
  degenerate_case("neutral_correlograms", "n_classes", "1", function() {
    nc(comm, coords, n_classes = 1)
  })
  degenerate_case("neutral_correlograms", "n_classes", "more classes than pairs", function() {
    nc(comm, coords, n_classes = 200)
  })
  degenerate_case("neutral_correlograms", "summary", "of a result with three species", function() {
    summary(nc(comm[, 1:3], coords), n_perm = 9)
  })

  # temporal_null(), function_change(), persistence(), equilibrium_check(): arrays with dimnames
  tn <- function(x, ...) temporal_null(x, n = 19, ...)$table$observed
  order_case("temporal_null", "x", "sites shuffled", function() tn(series),
             function() tn(series[p16, , ]))
  order_case("temporal_null", "x", "species shuffled", function() tn(series),
             function() tn(series[, p_sp, ]))
  order_case("temporal_null", "x", "steps out of order, with names (step60 ... step20)",
             function() tn(series), function() tn(series[, , 5:1]))
  order_case("temporal_null", "pairs", "by name or by position",
             function() tn(series, pairs = cbind(1, 3)),
             function() tn(series, pairs = cbind("step20", "step40")))
  for (a in c("permute", "shift", "communities")) {
    degenerate_case("temporal_null", "x", paste0("two steps (", a, ")"), function() {
      temporal_null(series[, , 1:2], algorithm = a, n = 19)
    })
    degenerate_case("temporal_null", "x", paste0("one step (", a, ")"), function() {
      temporal_null(series[, , 1, drop = FALSE], algorithm = a, n = 19)
    })
    degenerate_case("temporal_null", "x", paste0("one site (", a, ")"), function() {
      temporal_null(series[1, , , drop = FALSE], algorithm = a, n = 19)
    })
    degenerate_case("temporal_null", "x", paste0("one species (", a, ")"), function() {
      temporal_null(series[, 1, , drop = FALSE], algorithm = a, n = 19)
    })
    degenerate_case("temporal_null", "x", paste0("all zero (", a, ")"), function() {
      temporal_null(series * 0L, algorithm = a, n = 19)
    })
    degenerate_case("temporal_null", "x", paste0("NA (", a, ")"), function() {
      temporal_null(replace(series, 1, NA), algorithm = a, n = 19)
    })
    degenerate_case("temporal_null", "x", paste0("no dimnames (", a, ")"), function() {
      temporal_null(unname(series), algorithm = a, n = 19)
    })
    degenerate_case("temporal_null", "x", paste0("a matrix (", a, ")"), function() {
      temporal_null(comm, algorithm = a, n = 19)
    })
  }
  degenerate_case("temporal_null", "statistic", "returns NA", function() {
    temporal_null(series, statistic = function(a) NA_real_, n = 19)
  })
  degenerate_case("temporal_null", "statistic", "returns another length in each draw", function() {
    temporal_null(series, statistic = function(a) stats::runif(sample(2, 1)), n = 19)
  })
  degenerate_case("temporal_null", "statistic", "returns a character", function() {
    temporal_null(series, statistic = function(a) "a", n = 19)
  })

  long <- as.data.frame(as.table(series), responseName = "abundance", stringsAsFactors = FALSE)
  names(long)[1:3] <- c("site", "species", "step")
  long$step <- as.numeric(sub("step", "", long$step))
  pick_fc <- function(d) {
    d <- as.data.frame(d)
    d <- d[order(d$site, d$from, d$to), ]
    unname(as.matrix(d[, !names(d) %in% c("site")]))
  }
  order_case("function_change", "x", "array or long data frame", function() function_change(series),
             function() function_change(long), pick_fc)
  order_case("function_change", "x", "rows of the data frame shuffled",
             function() function_change(long),
             function() function_change(long[sample(nrow(long)), ]), pick_fc)
  order_case("function_change", "x", "sites of the array shuffled",
             function() function_change(series), function() function_change(series[p16, , ]),
             pick_fc)
  order_case("function_change", "x", "steps of the array out of order (names say so)",
             function() function_change(series), function() function_change(series[, , 5:1]),
             pick_fc)
  order_case("function_change", "x", "site and species as factors",
             function() function_change(long), function() {
               function_change(transform(long, site = factor(site), species = factor(species)))
             }, pick_fc)
  order_case("function_change", "x", "site names that look like numbers, as numbers",
             function() function_change(transform(long, site = match(site, sites16))),
             function() function_change(transform(long, site = as.character(match(site, sites16)))),
             pick_fc)
  order_case("function_change", "steps", "decreasing order asked",
             function() function_change(series, steps = c(20, 40)),
             function() function_change(series, steps = c(40, 20)), pick_fc)
  degenerate_case("function_change", "x", "one step", function() {
    function_change(series[, , 1, drop = FALSE])
  })
  degenerate_case("function_change", "x", "one species", function() {
    function_change(series[, 1, , drop = FALSE])
  })
  degenerate_case("function_change", "x", "one site", function() {
    function_change(series[1, , , drop = FALSE])
  })
  degenerate_case("function_change", "x", "array without step names", function() {
    function_change(unname(series))
  })
  degenerate_case("function_change", "x", "step names without numbers", function() {
    function_change(`dimnames<-`(series, list(sites16, species, letters[1:5])))
  })
  degenerate_case("function_change", "x", "NA in value", function() {
    function_change(replace(long, cbind(1, 4), NA))
  })
  degenerate_case("function_change", "x", "absences left out of the data frame", function() {
    function_change(long[long$abundance > 0, ])
  }, wrong = function(v) {
    !isTRUE(all.equal(pick_fc(v), pick_fc(function_change(long)), check.attributes = FALSE))
  })
  degenerate_case("function_change", "x", "step as character", function() {
    function_change(transform(long, step = as.character(step)))
  })
  degenerate_case("function_change", "x", "step as factor", function() {
    function_change(transform(long, step = factor(step)))
  }, wrong = function(v) !isTRUE(all.equal(pick_fc(v), pick_fc(function_change(long)))))
  degenerate_case("function_change", "x", "tibble",
      function() function_change(tibble::as_tibble(long)))
  degenerate_case("function_change", "x", "zero rows", function() function_change(long[0, ]))
  degenerate_case("function_change", "steps", "a step that does not exist", function() {
    function_change(series, steps = c(20, 45))
  })

  pick_p <- function(d) d[order(d$species), -1]
  order_case("persistence", "x", "species shuffled", function() persistence(series),
             function() persistence(series[, p_sp, ]), pick_p)
  order_case("persistence", "x", "sites shuffled", function() persistence(series),
             function() persistence(series[p16, , ]), pick_p)
  order_case("persistence", "x", "steps out of order (names say so)",
      function() persistence(series),
             function() persistence(series[, , c(2, 1, 3, 5, 4)]), pick_p)
  degenerate_case("persistence", "x", "one step", function() persistence(series[, , 1,
      drop = FALSE]))
  degenerate_case("persistence", "x", "two steps", function() persistence(series[, , 1:2]))
  degenerate_case("persistence", "x", "one species", function() persistence(series[, 1, ,
      drop = FALSE]))
  degenerate_case("persistence", "x", "one site", function() persistence(series[1, , ,
      drop = FALSE]))
  degenerate_case("persistence", "x", "NA", function() persistence(replace(series, 1, NA)))
  degenerate_case("persistence", "x", "matrix", function() persistence(comm))
  degenerate_case("persistence", "x", "no dimnames", function() persistence(unname(series)))
  degenerate_case("persistence", "window", "longer than the series", function() {
    persistence(series, window = 99)
  })
  degenerate_case("equilibrium_check", "x", "simulation without recorded steps", function() {
    equilibrium_check(simulate_metacommunity(land, species_traits(tree),
                                             competition_matrix(tree, "none"), n_steps = 20))
  })
  degenerate_case("equilibrium_check", "x", "simulation with five steps", function() {
    equilibrium_check(sim)
  })
  degenerate_case("equilibrium_check", "x", "an array", function() equilibrium_check(series))

  # observe_detection(): detection and availability per species, named; visits per step or
  # sites x steps
  od <- function(...) observe_detection(sim, ...)
  sp_sim <- colnames(sim$abundance)
  det <- stats::setNames(seq(0.1, 0.9, length.out = n_sp), sp_sim)
  pick_od <- function(r) r$comm
  order_case("observe_detection", "detection", "shuffled, with names", function() od(det),
             function() od(det[p_sp]), pick_od)
  order_case("observe_detection", "detection", "without names (position)", function() od(det),
             function() od(unname(det)), pick_od)
  order_case("observe_detection", "availability", "shuffled, with names",
             function() od(0.5, availability = det),
             function() od(0.5, availability = det[p_sp]), pick_od)
  vis <- matrix(sample(1:4, 16 * 5, replace = TRUE), 16, 5,
                dimnames = list(rownames(sim$abundance), dimnames(sim$history)[[3]]))
  order_case("observe_detection", "visits", "matrix with sites shuffled, with names",
             function() od(0.5, visits = vis), function() od(0.5, visits = vis[p16, ]), pick_od)
  order_case("observe_detection", "visits", "matrix with steps shuffled, with names",
             function() od(0.5, visits = vis), function() od(0.5, visits = vis[, 5:1]), pick_od)
  order_case("observe_detection", "visits", "vector per step, named, shuffled",
             function() od(0.5, visits = vis[1, ]), function() od(0.5, visits = vis[1, 5:1]),
             pick_od)
  degenerate_case("observe_detection", "detection", "names of other species", function() {
    od(stats::setNames(det, paste0("x", 1:n_sp)))
  })
  degenerate_case("observe_detection", "detection", "a species missing", function() od(det[-1]))
  degenerate_case("observe_detection", "detection", "names repeated", function() {
    od(stats::setNames(det, sp_sim[c(1, 1:7)]))
  })
  degenerate_case("observe_detection", "detection", "0", function() od(0))
  degenerate_case("observe_detection", "detection", "NA", function() od(NA_real_))
  degenerate_case("observe_detection", "visits", "0", function() od(0.5, visits = 0))
  degenerate_case("observe_detection", "visits", "wrong length", function() od(0.5, visits = 1:3))
  degenerate_case("observe_detection", "x", "mc_data without series", function() {
    observe_detection(mc_data(comm), 0.5)
  })
  degenerate_case("observe_detection", "x", "a matrix", function() observe_detection(comm, 0.5))

  degenerate_case("partner_turnover", "x", "simulation of an ecological run", function() {
    partner_turnover(sim)
  })
  degenerate_case("colonisation_history", "x", "simulation without evolution", function() {
    colonisation_history(sim)
  })
  degenerate_case("maladaptation", "x", "simulation without evolution", function() {
    maladaptation(sim)
  })
  degenerate_case("trophic_levels", "x", "simulation without a food web", function() {
    trophic_levels(sim)
  })
  degenerate_case("trophic_stats", "x", "simulation without a food web", function() {
    trophic_stats(sim)
  })
  degenerate_case("coexistence_mechanisms", "sim", "no env_time", function() {
    coexistence_mechanisms(sim)
  })
  degenerate_case("storage_effect", "sim", "no dormancy", function() storage_effect(sim,
      n_perm = 5))
}

# D. Functions of individuals (one row per individual) ----
# =================================================================================================
if (section("D")) {
  site_env <- unique(ind[, c("site", "env")])
  xy <- land$coords
  rownames(xy) <- rownames(sim$abundance)
  ind_calls <- list(
    community_index = function(d) community_index(d, stats::var, n_perm = 0),
    tstats = function(d) tstats(d, n_perm = 0),
    trait_flex = function(d) trait_flex(d, abundance = "abundance", formula = ~env,
                                        env = site_env),
    trait_gradient = function(d) trait_gradient(d, abundance = "abundance"),
    trait_densities = function(d) trait_densities(d, n = 64),
    population_shifts = function(d) population_shifts(d, width = 10),
    population_stats = function(d) population_stats(d, abundance = "abundance", coords = xy),
    nested_variance = function(d) nested_variance(d, "trait", c("site", "species")),
    plot_population_traits = function(d) plot_population_traits(d, n = 64))
  renumber <- function(d, f) {
    d$site <- f(match(d$site, unique(ind$site)) + 8)  # 9, 10, ... 24: "10" sorts before "9"
    d
  }
  for (f in names(ind_calls)) {
    g <- ind_calls[[f]]
    base <- function() g(ind)
    order_case(f, "individuals", "rows shuffled", base,
               function() g(ind[sample(nrow(ind)), ]), fingerprint)
    order_case(f, "individuals", "site and species as factors", base,
               function() g(transform(ind, site = factor(site), species = factor(species))),
               fingerprint)
    order_case(f, "individuals", "site as factor with levels in reverse and one unused", base,
               function() g(transform(ind, site = factor(site, levels = c("none",
                   rev(unique(site)))))),
               fingerprint)
    order_case(f, "individuals", "tibble", base, function() g(tibble::as_tibble(ind)), fingerprint)
    if (!f %in% c("trait_flex", "population_stats")) {  # these two take sites by name elsewhere
      order_case(f, "individuals", "sites named by numbers: integer or character",
                 function() g(renumber(ind, as.integer)),
                 function() g(renumber(ind, as.character)), fingerprint)
    }
    order_case(f, "individuals", "abundance integer or double", base,
               function() g(transform(ind, abundance = as.numeric(abundance))), fingerprint)
    one_sp <- ind[ind$species == names(which.max(table(ind$species))), ]
    one_site <- ind[ind$site == names(which.max(table(ind$site))), ]
    degenerate_case(f, "individuals", "one species", function() g(one_sp))
    degenerate_case(f, "individuals", "one site", function() g(one_site))
    degenerate_case(f, "individuals", "one individual per population", function() {
      g(ind[!duplicated(ind[, c("site", "species")]), ])
    })
    degenerate_case(f, "individuals", "one individual in all", function() g(ind[1, ]))
    degenerate_case(f, "individuals", "zero rows", function() g(ind[0, ]))
    degenerate_case(f, "individuals", "constant trait", function() {
      g(transform(ind, trait = 1, trait2 = 1, population_mean = 1))
    })
    degenerate_case(f, "individuals", "trait constant within populations", function() {
      g(transform(ind, trait = population_mean))
    })
    degenerate_case(f, "individuals", "NA in the trait", function() {
      g(transform(ind, trait = replace(trait, 1:3, NA),
                  population_mean = replace(population_mean, 1:3, NA)))
    })
    degenerate_case(f, "individuals", "trait all NA", function() g(transform(ind,
        trait = NA_real_)))
    degenerate_case(f, "individuals", "NA in site", function() {
      g(transform(ind, site = replace(site, 1:3, NA)))
    })
    degenerate_case(f, "individuals", "NA in species", function() {
      g(transform(ind, species = replace(species, 1:3, NA)))
    })
    degenerate_case(f, "individuals", "trait as character", function() {
      g(transform(ind, trait = as.character(trait), population_mean = as.character(trait)))
    })
    degenerate_case(f, "individuals", "trait as factor", function() {
      g(transform(ind, trait = factor(round(trait)), population_mean = factor(round(trait))))
    })
    degenerate_case(f, "individuals", "trait as integer", function() {
      g(transform(ind, trait = as.integer(round(trait)),
                  population_mean = as.integer(round(population_mean))))
    })
    degenerate_case(f, "individuals", "infinite trait", function() {
      g(transform(ind, trait = replace(trait, 1, Inf),
                  population_mean = replace(population_mean, 1, Inf)))
    })
    degenerate_case(f, "individuals", "a matrix", function() g(as.matrix(ind[, c("trait", "env")])))
    degenerate_case(f, "individuals", "column missing", function() g(ind[, names(ind) != "site"]))
    degenerate_case(f, "individuals", "abundance 0 or NA", function() {
      g(transform(ind, abundance = replace(replace(abundance, 1:6, 0), 7:12, NA)))
    })
    degenerate_case(f, "individuals", "abundance differs within a population", function() {
      g(transform(ind, abundance = replace(abundance, 1, abundance[1] + 5)))
    })
    degenerate_case(f, "individuals", "env differs within a site", function() {
      g(transform(ind, env = replace(env, 1, env[1] + 5)))
    })
  }
}

# E. Vectors and matrices parallel to others ----
# =================================================================================================
# drift_test(group, W), wright(group, dist), population_shifts(community), trait_flex(env),
# population_stats(coords), trait_change(), trait_gradient_*(), draw_trait_means(se),
# subsample_individuals(), trait_rarefaction(), neighbour metrics
if (section("E")) {
  # drift_test(): 10 groups of 8 individuals with three traits (simulated)
  set.seed(11)
  groups <- rep(paste0("g", sample(10:99, 10)), each = 8)
  centre <- matrix(stats::rnorm(30, sd = 2), 10, 3)[rep(1:10, each = 8), ]
  dt <- data.frame(group = groups, t1 = centre[, 1] + stats::rnorm(80),
                   t2 = centre[, 2] + stats::rnorm(80), t3 = centre[, 3] + stats::rnorm(80))
  shuffle80 <- sample(80)
  tm <- as.matrix(dt[, -1])
  W <- stats::cov(tm - centre)
  pick_dt <- function(r) unname(coef(r))
  base <- function() drift_test(dt, "group")
  order_case("drift_test", "x", "rows shuffled", base, function() drift_test(dt[shuffle80, ],
      "group"),
             pick_dt)
  order_case("drift_test", "group", "a vector or the name of a column", base,
             function() drift_test(tm, groups), pick_dt)
  order_case("drift_test", "group", "factor with levels in another order", base,
             function() drift_test(tm, factor(groups, levels = rev(unique(groups)))), pick_dt)
  order_case("drift_test", "group", "named vector, shuffled; x has row names", base, function() {
    drift_test(`rownames<-`(tm, paste0("i", 1:80)),
               stats::setNames(groups, paste0("i", 1:80))[shuffle80])
  }, pick_dt)
  order_case("drift_test", "x", "columns of traits shuffled", base,
             function() drift_test(dt[, c(1, 4, 2, 3)], "group"), pick_dt)
  order_case("drift_test", "x", "tibble", base, function() drift_test(tibble::as_tibble(dt),
      "group"),
             pick_dt)
  order_case("drift_test", "x", "group numbers as numbers", base, function() {
    drift_test(transform(dt, group = as.numeric(sub("g", "", group))), "group")
  }, pick_dt)
  order_case("drift_test", "W", "rows and columns shuffled, with names",
             function() drift_test(dt, "group", W = W),
             function() drift_test(dt, "group", W = W[c(3, 1, 2), c(3, 1, 2)]), pick_dt)
  order_case("drift_test", "W", "names on the rows only, shuffled",
             function() drift_test(dt, "group", W = W),
             function() drift_test(dt, "group", W = `colnames<-`(W[c(3, 1, 2), c(3, 1, 2)], NULL)),
             pick_dt)
  order_case("drift_test", "traits", "given in another order",
             function() drift_test(dt, "group", W = W),
             function() drift_test(dt, "group", traits = c("t3", "t1", "t2"), W = W), pick_dt)
  degenerate_case("drift_test", "x", "two groups", function() drift_test(dt[1:16, ], "group"))
  degenerate_case("drift_test", "x", "one group", function() drift_test(dt[1:8, ], "group"))
  degenerate_case("drift_test", "x", "one individual per group", function() {
    drift_test(dt[!duplicated(dt$group), ], "group")
  })
  degenerate_case("drift_test", "x", "one individual per group, correct = FALSE and W", function() {
    drift_test(dt[!duplicated(dt$group), ], "group", W = W, correct = FALSE)
  })
  degenerate_case("drift_test", "x", "a constant trait", function() {
    drift_test(transform(dt, t1 = 1), "group")
  })
  degenerate_case("drift_test", "x", "two traits equal", function() {
    drift_test(transform(dt, t1 = t2), "group")
  })
  degenerate_case("drift_test", "x", "NA in a trait", function() {
    drift_test(replace(dt, cbind(1, 2), NA), "group")
  })
  degenerate_case("drift_test", "x", "character trait column", function() {
    drift_test(transform(dt, t1 = as.character(t1)), "group")
  })
  degenerate_case("drift_test", "x", "integer traits", function() {
    drift_test(data.frame(group = groups, round(tm * 10)), "group")
  })
  degenerate_case("drift_test", "group", "NA", function() drift_test(tm, replace(groups, 1, NA)))
  degenerate_case("drift_test", "group", "wrong length", function() drift_test(tm, groups[-1]))
  degenerate_case("drift_test", "group", "column that does not exist", function() {
    drift_test(dt, "nope")
  })
  degenerate_case("drift_test", "W", "not symmetric", function() {
    drift_test(dt, "group", W = W + c(0, 1, 0))
  })
  degenerate_case("drift_test", "W", "singular", function() {
    drift_test(dt, "group", W = matrix(1, 3, 3))
  })
  degenerate_case("drift_test", "W", "wrong size", function() drift_test(dt, "group", W = W[1:2,
      1:2]))
  degenerate_case("drift_test", "W", "names of other traits", function() {
    drift_test(dt, "group", W = `dimnames<-`(W, list(letters[1:3], letters[1:3])))
  })

  # wright(): trait and population of each individual, distances among populations by name
  pops <- unique(groups)
  dmat <- as.matrix(stats::dist(matrix(stats::runif(20), 10, dimnames = list(pops, NULL))))
  pick_w <- function(r) {
    r <- as.data.frame(r)
    key <- apply(r[, 1:2], 1, function(p) paste(sort(as.character(p)), collapse = "-"))
    fingerprint(r[order(key), vapply(r, is.numeric, TRUE)])
  }
  base <- function() wright(dt$t1, groups, dmat, sigma = 0.1)
  order_case("wright", "dist", "rows and columns shuffled, with names", base,
             function() wright(dt$t1, groups, dmat[sample(10), ][, sample(10)], sigma = 0.1),
             pick_w)
  order_case("wright", "dist", "rows and columns shuffled together", base, function() {
    o <- sample(10)
    wright(dt$t1, groups, dmat[o, o], sigma = 0.1)
  }, pick_w)
  order_case("wright", "dist", "a dist object with labels", base,
             function() wright(dt$t1, groups, stats::as.dist(dmat), sigma = 0.1), pick_w)
  order_case("wright", "x", "x and group shuffled together", base,
             function() wright(dt$t1[shuffle80], groups[shuffle80], dmat, sigma = 0.1), pick_w)
  order_case("wright", "x", "named x shuffled alone, group named too", base, function() {
    wright(stats::setNames(dt$t1, paste0("i", 1:80))[shuffle80],
           stats::setNames(groups, paste0("i", 1:80)), dmat, sigma = 0.1)
  }, pick_w)
  order_case("wright", "group", "factor", base,
             function() wright(dt$t1, factor(groups), dmat, sigma = 0.1), pick_w)
  order_case("wright", "group", "numbers, dist named by the numbers",
             function() wright(dt$t1, sub("g", "", groups),
                               `dimnames<-`(dmat, list(sub("g", "", pops), sub("g", "", pops))),
                               sigma = 0.1),
             function() wright(dt$t1, as.numeric(sub("g", "", groups)),
                               `dimnames<-`(dmat, list(sub("g", "", pops), sub("g", "", pops))),
                               sigma = 0.1), pick_w)
  degenerate_case("wright", "dist", "no names", function() wright(dt$t1, groups, unname(dmat), 0.1))
  degenerate_case("wright", "dist", "names repeated", function() {
    wright(dt$t1, groups, `dimnames<-`(dmat, list(pops[c(1, 1:9)], pops[c(1, 1:9)])), 0.1)
  })
  degenerate_case("wright", "dist", "not symmetric", function() {
    wright(dt$t1, groups, dmat + upper.tri(dmat), 0.1)
  })
  degenerate_case("wright", "dist", "NA", function() wright(dt$t1, groups, replace(dmat, 2, NA),
      0.1))
  degenerate_case("wright", "dist", "zero distance between two populations", function() {
    wright(dt$t1, groups, replace(dmat, c(2, 11), 0), 0.1)
  })
  degenerate_case("wright", "x", "one population", function() wright(dt$t1[1:8], groups[1:8], dmat,
      0.1))
  degenerate_case("wright", "x", "two populations", function() {
    wright(dt$t1[1:16], groups[1:16], dmat, 0.1)
  })
  degenerate_case("wright", "x", "one individual per population", function() {
    wright(dt$t1[!duplicated(groups)], pops, dmat, 0.1)
  })
  degenerate_case("wright", "x", "constant", function() wright(dt$t1 * 0, groups, dmat, 0.1))
  degenerate_case("wright", "x", "constant within populations", function() {
    wright(centre[, 1], groups, dmat, 0.1)
  })
  degenerate_case("wright", "x", "NA", function() wright(replace(dt$t1, 1, NA), groups, dmat, 0.1))
  degenerate_case("wright", "x", "integer", function() {
    wright(as.integer(round(dt$t1 * 10)), groups, dmat, 0.1)
  })
  degenerate_case("wright", "x", "zero length", function() wright(numeric(), character(), dmat,
      0.1))
  degenerate_case("wright", "x", "a one-column data frame", function() {
    wright(dt["t1"], groups, dmat, 0.1)
  })
  degenerate_case("wright", "group", "NA", function() wright(dt$t1, replace(groups, 1, NA), dmat,
      0.1))
  degenerate_case("wright", "sigma", "several values, one zero", function() {
    wright(dt$t1, groups, dmat, c(0, 0.1))
  })

  # population_shifts(community =): sites in rows, species in columns
  site_names <- rownames(sim$abundance)
  community <- sim$abundance
  pick_ps <- function(r) unlist(r[c("n_populations", "n_species")])
  ps <- function(community, ...) population_shifts(ind, width = 10, community = community, ...)
  # the random halves take the same draws when the individuals are the same, so only the
  # community changes here and the estimates must not
  pick_coef <- function(r) unname(coef(r))
  base <- function() ps(community)
  order_case("population_shifts", "community", "sites shuffled", base,
             function() ps(community[p16, ]), pick_coef)
  order_case("population_shifts", "community", "species shuffled", base,
             function() ps(community[, p_sp]), pick_coef)
  order_case("population_shifts", "community", "data frame", base,
             function() ps(as.data.frame(community)), pick_coef)
  order_case("population_shifts", "community", "a species never measured added", base,
             function() ps(cbind(community, other = 0L)), pick_coef)
  degenerate_case("population_shifts", "community", "no row names",
      function() ps(unname(community)))
  degenerate_case("population_shifts", "community", "a site missing", function() ps(community[-5,
      ]))
  degenerate_case("population_shifts", "community", "a measured species missing", function() {
    ps(community[, -2])
  })
  degenerate_case("population_shifts", "community", "a measured species with abundance 0",
      function() {
    ps(replace(community, cbind(1:16, 2), 0))
  })
  degenerate_case("population_shifts", "community", "site names repeated", function() {
    ps(`rownames<-`(community, site_names[c(1, 1:15)]))
  })
  degenerate_case("population_shifts", "community", "NA", function() ps(replace(community, 1, NA)))
  degenerate_case("population_shifts", "community", "tibble", function() {
    ps(tibble::as_tibble(community))
  })
  degenerate_case("population_shifts", "env", "two columns, one constant", function() {
    population_shifts(transform(ind, e2 = 1), env = c("env", "e2"), width = 10)
  })
  degenerate_case("population_shifts", "env", "constant", function() {
    population_shifts(transform(ind, env = 1), width = 10)
  })
  degenerate_case("population_shifts", "width", "NULL with few populations", function() {
    population_shifts(ind[ind$site %in% site_names[5:8], ])
  })

  # trait_flex(env =): matched to the sites by name (help)
  site_env <- unique(ind[, c("site", "env")])
  tf <- function(env, ...) trait_flex(ind, abundance = "abundance", formula = ~env, env = env, ...)
  pick_tf <- fingerprint
  base <- function() tf(site_env)
  order_case("trait_flex", "env", "rows shuffled", base,
             function() tf(site_env[sample(nrow(site_env)), ]), pick_tf)
  order_case("trait_flex", "env", "site as factor", base,
             function() tf(transform(site_env, site = factor(site))), pick_tf)
  order_case("trait_flex", "env", "sites in row names only", base,
             function() tf(data.frame(env = site_env$env, row.names = site_env$site)), pick_tf)
  order_case("trait_flex", "env", "tibble", base, function() tf(tibble::as_tibble(site_env)),
      pick_tf)
  order_case("trait_flex", "env", "more sites than the individuals have", base, function() {
    tf(rbind(site_env, data.frame(site = "other", env = 1000)))
  }, pick_tf)
  degenerate_case("trait_flex", "env", "a site twice, with two values", function() {
    tf(rbind(site_env, transform(site_env[1, ], env = env + 50)))
  })
  degenerate_case("trait_flex", "env", "NA in a site", function() {
    tf(transform(site_env, env = replace(env, 1, NA)))
  })
  degenerate_case("trait_flex", "env", "constant", function() tf(transform(site_env, env = 1)))
  degenerate_case("trait_flex", "env", "factor predictor", function() {
    trait_flex(ind, formula = ~f, env = transform(site_env, f = factor(rep(c("a", "b"),
                                                                           length.out = nrow(
                                                                               site_env)))))
  })
  degenerate_case("trait_flex", "env", "factor predictor with one level", function() {
    trait_flex(ind, formula = ~f, env = transform(site_env, f = factor("a")))
  })
  degenerate_case("trait_flex", "env", "as many terms as sites", function() {
    trait_flex(ind, formula = ~site, env = site_env)
  })
  degenerate_case("trait_flex", "formula", "variable not in env", function() {
    trait_flex(ind, formula = ~nope, env = site_env)
  })
  degenerate_case("trait_flex", "formula", "no intercept", function() {
    trait_flex(ind, formula = ~env - 1, env = site_env)
  })
  degenerate_case("trait_flex", "formula", "two-sided", function() {
    trait_flex(ind, formula = trait ~ env, env = site_env)
  })

  # population_stats(coords =): row names are the sites
  xy <- land$coords
  rownames(xy) <- site_names
  pst <- function(coords) population_stats(ind, abundance = "abundance", coords = coords)
  order_case("population_stats", "coords", "rows shuffled, with names", function() pst(xy),
             function() pst(xy[p16, ]))
  order_case("population_stats", "coords", "data frame", function() pst(xy),
             function() pst(as.data.frame(xy)[p16, ]))
  degenerate_case("population_stats", "coords", "row names that are not the sites", function() {
    pst(`rownames<-`(xy, seq_len(16)))
  }, wrong = function(v) all(is.na(v[c("near", "far", "dist_cor")])))
  degenerate_case("population_stats", "coords", "a site missing", function() pst(xy[-5, ]))
  degenerate_case("population_stats", "coords", "tibble (no row names)", function() {
    pst(tibble::as_tibble(xy))
  })
  degenerate_case("population_stats", "coords", "NA", function() pst(replace(xy, 1, NA)))
  degenerate_case("population_stats", "step", "one step", function() {
    population_stats(transform(ind, step = 1), step = "step")
  })

  # trait_change() on a data frame of populations: two steps
  pop <- ind[!duplicated(ind[, c("site", "species")]),
             c("site", "species", "abundance", "population_mean")]
  names(pop)[4] <- "trait"
  tc_data <- rbind(cbind(pop, step = 1), cbind(transform(pop, trait = trait + 1,
                                                         abundance = rev(abundance)), step = 2))
  tc_data$genetic <- tc_data$trait - 0.5 * (tc_data$step == 2)
  pick_tc <- fingerprint
  base <- function() trait_change(tc_data, genetic = "genetic")
  order_case("trait_change", "x", "rows shuffled", base,
             function() trait_change(tc_data[sample(nrow(tc_data)), ], genetic = "genetic"),
             pick_tc)
  order_case("trait_change", "x", "site and species as factors", base, function() {
    trait_change(transform(tc_data, site = factor(site), species = factor(species)),
                 genetic = "genetic")
  }, pick_tc)
  order_case("trait_change", "x", "tibble", base,
             function() trait_change(tibble::as_tibble(tc_data), genetic = "genetic"), pick_tc)
  order_case("trait_change", "x", "absent populations as rows of abundance 0 with NA trait", base,
             function() {
               absent <- expand.grid(site = unique(tc_data$site), species = unique(tc_data$species),
                                     step = 1:2, stringsAsFactors = FALSE)
               absent <- absent[!paste(absent$site, absent$species, absent$step) %in%
                                  paste(tc_data$site, tc_data$species, tc_data$step), ]
               trait_change(rbind(tc_data, cbind(absent, abundance = 0, trait = NA,
                                                 genetic = NA)[names(tc_data)]),
                            genetic = "genetic")
             }, pick_tc)
  order_case("trait_change", "x", "step as integer", base,
             function() trait_change(transform(tc_data, step = as.integer(step)),
                                     genetic = "genetic"), pick_tc)
  degenerate_case("trait_change", "x", "one step",
      function() trait_change(tc_data[tc_data$step == 1, ]))
  degenerate_case("trait_change", "x", "one species", function() {
    trait_change(tc_data[tc_data$species == tc_data$species[1], ])
  })
  degenerate_case("trait_change", "x", "one site", function() {
    trait_change(tc_data[tc_data$site == tc_data$site[1], ])
  })
  degenerate_case("trait_change", "x", "no species shared between the steps", function() {
    trait_change(transform(tc_data, species = paste0(species, step)))
  })
  degenerate_case("trait_change", "x", "zero rows", function() trait_change(tc_data[0, ]))
  degenerate_case("trait_change", "x", "a population twice in a step", function() {
    trait_change(rbind(tc_data, tc_data[1, ]))
  })
  degenerate_case("trait_change", "x", "NA in site", function() {
    trait_change(transform(tc_data, site = replace(site, 1, NA)))
  })
  degenerate_case("trait_change", "x", "NA in species", function() {
    trait_change(transform(tc_data, species = replace(species, 1, NA)))
  })
  degenerate_case("trait_change", "x", "NA in step", function() {
    trait_change(transform(tc_data, step = replace(step, 1, NA)))
  })
  degenerate_case("trait_change", "x", "trait as character", function() {
    trait_change(transform(tc_data, trait = as.character(trait)))
  })
  degenerate_case("trait_change", "x", "all abundances zero in a step", function() {
    trait_change(transform(tc_data, abundance = abundance * (step == 1)))
  })
  degenerate_case("trait_change", "x", "a matrix", function() trait_change(as.matrix(tc_data[,
      3:5])))
  degenerate_case("trait_change", "x", "column missing", function() trait_change(tc_data[, -1]))
  degenerate_case("trait_change", "genetic", "NA", function() {
    trait_change(transform(tc_data, genetic = replace(genetic, 1, NA)), genetic = "genetic")
  })
  degenerate_case("trait_change", "x", "simulation without evolution", function() trait_change(sim))

  # trait_gradient_test(), trait_gradient_phylo(), trait_gradient_weights(): take the tree
  tg <- attempt(function() trait_gradient(ind, abundance = "abundance"))$value
  tree_sim <- sim$tree
  for (nl in c("species", "phylo", "bm", "curveball", "permute")) {
    degenerate_case("trait_gradient_test", "x", paste0("null = ", nl), function() {
      trait_gradient_test(tg, n_null = 9, null = nl, tree = tree_sim)
    })
    degenerate_case("trait_gradient_test", "x", paste0("two species, null = ", nl), function() {
      sp2 <- names(sort(table(ind$species), decreasing = TRUE))[1:2]
      trait_gradient_test(trait_gradient(ind[ind$species %in% sp2, ]), n_null = 9, null = nl,
                          tree = tree_sim)
    })
    degenerate_case("trait_gradient_test", "x", paste0("one species, null = ", nl), function() {
      sp1 <- names(sort(table(ind$species), decreasing = TRUE))[1]
      trait_gradient_test(trait_gradient(ind[ind$species %in% sp1, ]), n_null = 9, null = nl,
                          tree = tree_sim)
    })
  }
  order_case("trait_gradient_test", "tree", "tips in another order (observed statistics)",
             function() trait_gradient_test(tg, n_null = 9, null = "phylo", tree = tree_sim),
             function() trait_gradient_test(tg, n_null = 9, null = "phylo",
                                            tree = reorder_tree(tree_sim)),
             function(r) r$statistics$observed)
  degenerate_case("trait_gradient_test", "tree", "a species missing from the tree", function() {
    trait_gradient_test(tg, n_null = 9, null = "phylo",
                        tree = ape::drop.tip(tree_sim, tg$species$species[1]))
  })
  degenerate_case("trait_gradient_test", "tree", "no branch lengths", function() {
    trait_gradient_test(tg, n_null = 9, null = "bm",
                        tree = replace(tree_sim, "edge.length", list(NULL)))
  })
  degenerate_case("trait_gradient_test", "tree", "missing", function() {
    trait_gradient_test(tg, n_null = 9, null = "phylo")
  })
  tgp <- function(tree, ...) trait_gradient_phylo(tg, tree, n_boot = 5, ...)
  order_case("trait_gradient_phylo", "tree", "tips in another order", function() tgp(tree_sim),
             function() tgp(reorder_tree(tree_sim)),
             function(r) coef(r))
  degenerate_case("trait_gradient_phylo", "tree", "no branch lengths", function() {
    tgp(replace(tree_sim, "edge.length", list(NULL)))
  })
  degenerate_case("trait_gradient_phylo", "tree", "not ultrametric", function() {
    tgp(replace(tree_sim, "edge.length",
                list(tree_sim$edge.length * seq_len(nrow(tree_sim$edge)))))
  })
  degenerate_case("trait_gradient_phylo", "tree", "star", function() {
    tgp(ape::compute.brlen(ape::stree(n_sp, tip.label = tree_sim$tip.label), 1))
  })
  degenerate_case("trait_gradient_phylo", "tree", "zero-length terminal branches", function() {
    tgp(replace(tree_sim, "edge.length",
                list(ifelse(tree_sim$edge[, 2] <= 2, 0, tree_sim$edge.length))))
  })
  degenerate_case("trait_gradient_phylo", "tree", "most species missing from the tree", function() {
    tgp(ape::keep.tip(tree_sim, tree_sim$tip.label[1:3]))
  })
  degenerate_case("trait_gradient_phylo", "tree", "tips that are not the species", function() {
    tgp(ape::rcoal(n_sp))
  })
  degenerate_case("trait_gradient_weights", "data", "abundance missing", function() {
    trait_gradient_weights(ind, abundance = NULL)
  })
  degenerate_case("trait_gradient_weights", "data", "the individuals", function() {
    trait_gradient_weights(ind, abundance = "abundance")
  })

  # draw_trait_means(se): "in the order of mean or named by species as mean is"
  se <- stats::setNames(seq(0, 0.7, 0.1), species)
  order_case("draw_trait_means", "se", "shuffled, with names",
             function() draw_trait_means(trait, se), function() draw_trait_means(trait, se[p_sp]))
  degenerate_case("draw_trait_means", "se", "names of other species", function() {
    draw_trait_means(trait, stats::setNames(se, letters[1:n_sp]))
  })
  degenerate_case("draw_trait_means", "se", "names repeated", function() {
    draw_trait_means(trait, stats::setNames(se, species[c(1, 1:7)]))
  })
  degenerate_case("draw_trait_means", "se", "one value for all", function() draw_trait_means(trait,
      0.1))
  degenerate_case("draw_trait_means", "se", "NA", function() {
    draw_trait_means(trait, replace(se, 1, NA))
  })
  degenerate_case("draw_trait_means", "mean", "NA", function() {
    draw_trait_means(replace(trait, 1, NA), se)
  })
  degenerate_case("draw_trait_means", "mean", "zero length", function() {
    draw_trait_means(numeric(), numeric())
  })
  degenerate_case("draw_trait_means", "mean", "negative on the log scale", function() {
    draw_trait_means(trait, se, scale = "log")
  })

  # subsample_individuals(), trait_rarefaction(): random, so only classes and degenerate input
  order_case("subsample_individuals", "individuals", "site as factor or character",
             function() subsample_individuals(ind, n = 2),
             function() subsample_individuals(transform(ind, site = factor(site)), n = 2),
             function(d) d$trait)
  order_case("subsample_individuals", "individuals", "tibble",
             function() subsample_individuals(ind, n = 2),
             function() subsample_individuals(tibble::as_tibble(ind), n = 2), function(d) d$trait)
  order_case("subsample_individuals", "cover", "abundance column integer or double",
             function() subsample_individuals(ind, cover = 0.8, abundance = "abundance"),
             function() subsample_individuals(transform(ind, abundance = abundance + 0),
                                              cover = 0.8, abundance = "abundance"),
             function(d) d$trait)
  degenerate_case("subsample_individuals", "individuals", "zero rows", function() {
    subsample_individuals(ind[0, ], n = 2)
  })
  degenerate_case("subsample_individuals", "individuals", "NA in site", function() {
    subsample_individuals(transform(ind, site = replace(site, 1:3, NA)), n = 2)
  }, wrong = function(d) nrow(d) > 0 && !anyNA(d$site) && FALSE)
  degenerate_case("subsample_individuals", "n", "larger than every population", function() {
    subsample_individuals(ind, n = 100)
  })
  degenerate_case("subsample_individuals", "cover", "abundance with NA", function() {
    subsample_individuals(transform(ind, abundance = replace(abundance, 1:6, NA)), cover = 0.8,
                          abundance = "abundance")
  })
  degenerate_case("subsample_individuals", "cover", "abundance all zero", function() {
    subsample_individuals(transform(ind, abundance = 0), cover = 0.8, abundance = "abundance")
  })
  degenerate_case("trait_rarefaction", "individuals", "default", function() {
    trait_rarefaction(ind, n = 2:3, reps = 2)
  })
  degenerate_case("trait_rarefaction", "individuals", "one site", function() {
    trait_rarefaction(ind[ind$site == "site5", ], n = 2:3, reps = 2)
  })
  degenerate_case("trait_rarefaction", "individuals", "one individual per population", function() {
    trait_rarefaction(ind[!duplicated(ind[, c("site", "species")]), ], reps = 2)
  })
  degenerate_case("trait_rarefaction", "individuals", "zero rows", function() {
    trait_rarefaction(ind[0, ], reps = 2)
  })
  degenerate_case("trait_rarefaction", "statistic", "returns no names", function() {
    trait_rarefaction(ind, statistic = function(d) mean(d$trait), n = 2:3, reps = 2)
  })
  degenerate_case("trait_rarefaction", "statistic", "returns NA", function() {
    trait_rarefaction(ind, statistic = function(d) c(a = NA_real_), n = 2:3, reps = 2)
  })
  degenerate_case("trait_rarefaction", "cover", "with abundance", function() {
    trait_rarefaction(ind, cover = c(0.5, 1), abundance = "abundance", reps = 2)
  })

  # community_index() and tstats() with nulls, and their summaries
  for (nl in c("local", "regional.ind", "regional.pop", "regional.pop.prab")) {
    degenerate_case("community_index", "null", paste0(nl, ", one site"), function() {
      community_index(ind[ind$site == "site5", ], stats::var, null = nl, n_perm = 9)
    })
    degenerate_case("community_index", "null", paste0(nl, ", one species per site"), function() {
      community_index(ind[!duplicated(ind$site), ], stats::var, null = nl, n_perm = 9)
    })
  }
  degenerate_case("community_index", "index", "returns two numbers", function() {
    community_index(ind, range, n_perm = 9)
  })
  degenerate_case("community_index", "index", "returns NA", function() {
    community_index(ind, function(x) NA_real_, n_perm = 9)
  })
  degenerate_case("community_index", "index", "list without names", function() {
    community_index(ind, list(stats::var, mnnd), n_perm = 9)
  })
  degenerate_case("community_index", "traits", "two traits, multivariate", function() {
    community_index(ind, function(x) sum(stats::var(x)), traits = c("trait", "trait2"),
                    multivariate = TRUE, n_perm = 9)
  })
  ts <- attempt(function() tstats(ind, n_perm = 9))$value
  degenerate_case("tstats_summary", "x", "tstats with nulls", function() tstats_summary(ts))
  degenerate_case("tstats_summary", "x", "tstats without nulls", function() {
    tstats_summary(tstats(ind, n_perm = 0))
  })
  degenerate_case("null_intervals", "x", "tstats without nulls", function() {
    null_intervals(tstats(ind, n_perm = 0))
  })
  degenerate_case("null_intervals", "x", "one site", function() {
    null_intervals(tstats(ind[ind$site == "site5", ], n_perm = 9))
  })
  degenerate_case("plot.tstats", "x", "one site", function() {
    ggplot2::ggplot_build(plot(tstats(ind[ind$site == "site5", ], n_perm = 9)))
  })
  degenerate_case("tstats", "method", "cati, sites as numbers", function() {
    tstats(transform(ind, site = match(site, unique(site))), method = "cati", n_perm = 3)
  })

  # neighbour metrics and moments of a vector of trait values
  metrics <- list(cvnd = cvnd, cvnnd = cvnnd, max_nnd = max_nnd, min_nnd = min_nnd, mnd = mnd,
                  mnnd = mnnd, mst_length = mst_length, mst_ratio = mst_ratio, sdnd = sdnd,
                  sdnnd = sdnnd, nn_distances = nn_distances, trait_kurtosis = trait_kurtosis,
                  trait_range = trait_range)
  v <- stats::rnorm(9)
  m2 <- matrix(stats::rnorm(18), 9)
  for (f in names(metrics)) {
    g <- metrics[[f]]
    order_case(f, "x", "values shuffled", function() g(v), function() g(sample(v)), fingerprint)
    if (!f %in% c("trait_kurtosis", "trait_range")) {  # these two take a single trait
      order_case(f, "x", "rows of a matrix shuffled", function() g(m2),
                 function() g(m2[sample(9), ]), fingerprint)
      order_case(f, "x", "matrix or data frame", function() g(m2), function() g(as.data.frame(m2)),
                 fingerprint)
    }
    order_case(f, "x", "integer or double", function() g(c(1L, 4L, 9L, 11L)),
               function() g(c(1, 4, 9, 11)), fingerprint)
    degenerate_case(f, "x", "one value", function() g(1))
    degenerate_case(f, "x", "two values", function() g(c(1, 3)))
    degenerate_case(f, "x", "three values", function() g(c(1, 3, 7)))
    degenerate_case(f, "x", "zero length", function() g(numeric()))
    degenerate_case(f, "x", "all equal", function() g(rep(2, 5)))
    degenerate_case(f, "x", "ties", function() g(c(1, 1, 2, 2, 5)))
    degenerate_case(f, "x", "NA, na.rm = FALSE", function() g(c(1, NA, 3, 7)))
    degenerate_case(f, "x", "NA, na.rm = TRUE", function() g(c(1, NA, 3, 7), na.rm = TRUE),
                    wrong = function(r) !isTRUE(all.equal(r, g(c(1, 3, 7)))))
    degenerate_case(f, "x", "matrix with NA in one cell, na.rm = TRUE", function() {
      g(replace(m2, 1, NA), na.rm = TRUE)
    })
    degenerate_case(f, "x", "character", function() g(c("a", "b", "c")))
    degenerate_case(f, "x", "factor", function() g(factor(c(1, 3, 7))))
    degenerate_case(f, "x", "infinite", function() g(c(1, Inf, 3)))
    degenerate_case(f, "x", "one-row matrix", function() g(m2[1, , drop = FALSE]))
  }
}

# F. DAMOCLES, regimes of edges and histories of discrete characters ----
# =================================================================================================
if (section("F")) {
  pa <- (comm[1:3, ] > 3) * 1
  pa[, 1] <- c(1, 0, 1)
  n_edge <- nrow(tree$edge)
  # the edges of the rotated tree, matched to those of the tree by the tips below each one
  below <- function(tr) vapply(tr$edge[, 2], function(n) {
    paste(sort(tr$tip.label[if (n <= n_sp) n else ape::prop.part(tr)[[n - n_sp]]]), collapse = " ")
  }, "")
  edge_map <- match(below(tree_shuffled), below(tree))  # edge of `tree` for each rotated edge
  regime <- clade_regimes(tree, list(fast = cherry))
  covariate <- stats::runif(n_edge, 0.5, 2)
  ll <- function(comm, tree, ...) damocles_loglik(comm, tree, gamma = 0.5, mu = 0.3, ...)
  order_case("damocles_loglik", "comm", "species shuffled", function() ll(pa, tree),
             function() ll(pa[, p_sp], tree))
  order_case("damocles_loglik", "tree", "tips in another order", function() ll(pa, tree),
             function() ll(pa, tree_shuffled))
  order_case("damocles_loglik", "comm", "named vector, shuffled", function() ll(pa[1, ], tree),
             function() ll(pa[1, p_sp], tree))
  order_case("damocles_loglik", "comm", "data frame or tibble", function() ll(pa, tree),
             function() ll(tibble::as_tibble(pa), tree))
  order_case("damocles_loglik", "comm", "logical or counts", function() ll(pa, tree),
             function() ll(comm[1:3, ] > 3 | cbind(c(TRUE, FALSE, TRUE), matrix(FALSE, 3, 7)),
                 tree))
  order_case("damocles_loglik", "gamma", "per edge, edges of the tree in another order",
             function() damocles_loglik(pa, tree, gamma = covariate, mu = 0.3),
             function() damocles_loglik(pa, tree_shuffled, gamma = covariate[edge_map], mu = 0.3))
  order_case("damocles_loglik", "gamma", "per edge, named by an order that is not the tree's",
             function() damocles_loglik(pa, tree, gamma = covariate, mu = 0.3),
             function() damocles_loglik(pa, tree, mu = 0.3,
                                        gamma = stats::setNames(covariate, seq_len(n_edge))[
                                          rev(seq_len(n_edge))]),
             expected = "FA")
  degenerate_case("damocles_loglik", "comm", "no names", function() ll(unname(pa), tree))
  degenerate_case("damocles_loglik", "comm", "unnamed vector", function() ll(unname(pa[1, ]), tree))
  degenerate_case("damocles_loglik", "comm", "all absent", function() ll(pa * 0, tree))
  degenerate_case("damocles_loglik", "comm", "all present", function() ll(pa * 0 + 1, tree))
  degenerate_case("damocles_loglik", "comm", "NA", function() ll(replace(pa, 1, NA), tree))
  degenerate_case("damocles_loglik", "comm", "species repeated", function() {
    ll(`colnames<-`(pa, species[c(1, 1:7)]), tree)
  })
  degenerate_case("damocles_loglik", "comm", "no species of the tree", function() {
    ll(`colnames<-`(pa, letters[1:n_sp]), tree)
  })
  degenerate_case("damocles_loglik", "comm", "character", function() {
    ll(matrix("1", 1, n_sp, dimnames = list(NULL, species)), tree)
  })
  degenerate_case("damocles_loglik", "comm", "zero rows", function() ll(pa[0, ], tree))
  degenerate_case("damocles_loglik", "tree", "two tips", function() {
    ll(pa[, 1:2], ape::keep.tip(tree, species[1:2]))
  })
  degenerate_case("damocles_loglik", "tree", "polytomy", function() {
    ll(pa, ape::di2multi(replace(tree, "edge.length",
                                 list(replace(tree$edge.length,
                                              which(tree$edge[, 2] > n_sp)[1], 0)))))
  })
  degenerate_case("damocles_loglik", "tree", "no branch lengths", function() {
    ll(pa, replace(tree, "edge.length", list(NULL)))
  })
  degenerate_case("damocles_loglik", "tree", "not ultrametric", function() {
    ll(pa, replace(tree, "edge.length", list(tree$edge.length * seq_len(n_edge))))
  })
  degenerate_case("damocles_loglik", "tree", "zero-length branches", function() {
    ll(pa, replace(tree, "edge.length", list(tree$edge.length * 0)))
  })
  degenerate_case("damocles_loglik", "tree", "unrooted", function() ll(pa, ape::unroot(tree)))
  degenerate_case("damocles_loglik", "gamma", "0", function() damocles_loglik(pa, tree, 0, 0.3))
  degenerate_case("damocles_loglik", "gamma", "0 and mu 0", function() damocles_loglik(pa, tree, 0,
      0))
  degenerate_case("damocles_loglik", "gamma", "wrong length", function() {
    damocles_loglik(pa, tree, c(1, 2), 0.3)
  })
  degenerate_case("damocles_loglik", "gamma", "huge", function() damocles_loglik(pa, tree, 1e6,
      1e6))

  fit <- function(comm, tree, ...) damocles_fit(comm, tree, shared = TRUE, ...)
  pick_fit <- function(r) unlist(r[intersect(names(r), c("loglik", "gamma", "mu"))])
  pick_fit <- function(r) fingerprint(as.data.frame(r)[, vapply(as.data.frame(r), is.numeric,
      TRUE)])
  order_case("damocles_fit", "comm", "species shuffled", function() fit(pa, tree),
             function() fit(pa[, p_sp], tree), pick_fit)
  order_case("damocles_fit", "tree", "tips in another order", function() fit(pa, tree),
             function() fit(pa, tree_shuffled), pick_fit)
  order_case("damocles_fit", "regimes", "edges of the tree in another order, regimes follow",
             function() fit(pa, tree, regimes = regime),
             function() fit(pa, tree_shuffled, regimes = regime[edge_map]), pick_fit)
  order_case("damocles_fit", "regimes", "factor or character",
             function() fit(pa, tree, regimes = as.character(regime)),
             function() fit(pa, tree, regimes = factor(regime)), pick_fit)
  order_case("damocles_fit", "regimes", "regimes of one tree given with the same tree reordered",
             function() fit(pa, tree, regimes = regime),
             function() fit(pa, tree_shuffled, regimes = regime), pick_fit)
  order_case("damocles_fit", "edge_covariate", "edges in another order, covariate follows",
             function() fit(pa, tree, edge_covariate = covariate),
             function() fit(pa, tree_shuffled, edge_covariate = covariate[edge_map]), pick_fit)
  degenerate_case("damocles_fit", "comm", "one community, all absent", function() {
    damocles_fit(pa[1, , drop = FALSE] * 0, tree)
  })
  degenerate_case("damocles_fit", "comm", "one community, all present", function() {
    damocles_fit(pa[1, , drop = FALSE] * 0 + 1, tree)
  })
  degenerate_case("damocles_fit", "comm", "one species present", function() {
    damocles_fit(replace(pa[1, , drop = FALSE] * 0, 1, 1), tree)
  })
  degenerate_case("damocles_fit", "regimes", "one regime", function() {
    fit(pa, tree, regimes = rep("a", n_edge))
  })
  degenerate_case("damocles_fit", "regimes", "a regime on one edge", function() {
    fit(pa, tree, regimes = c("b", rep("a", n_edge - 1)))
  })
  degenerate_case("damocles_fit", "regimes", "NA", function() {
    fit(pa, tree, regimes = c(NA, rep("a", n_edge - 1)))
  })
  degenerate_case("damocles_fit", "regimes", "wrong length", function() {
    fit(pa, tree, regimes = c("a", "b"))
  })
  degenerate_case("damocles_fit", "regimes", "one value per tip, named by tip", function() {
    fit(pa, tree, regimes = stats::setNames(rep(c("a", "b"), 4), species))
  })
  degenerate_case("damocles_fit", "edge_covariate", "constant", function() {
    fit(pa, tree, edge_covariate = rep(1, n_edge))
  })
  degenerate_case("damocles_fit", "edge_covariate", "zero", function() {
    fit(pa, tree, edge_covariate = replace(covariate, 1, 0))
  })
  degenerate_case("damocles_fit", "edge_covariate", "NA", function() {
    fit(pa, tree, edge_covariate = replace(covariate, 1, NA))
  })
  degenerate_case("damocles_fit", "edge_covariate", "dr_rates(per = 'tip'), named by tip",
      function() {
    fit(pa, tree, edge_covariate = dr_rates(tree, "tip"))
  })
  degenerate_case("damocles_lrt", "null", "the two fits swapped", function() {
    damocles_lrt(fit(pa, tree, regimes = regime), fit(pa, tree))
  })
  degenerate_case("damocles_lrt", "null", "fits of different communities", function() {
    damocles_lrt(fit(pa[1:2, ], tree), fit(pa, tree, regimes = regime))
  })
  degenerate_case("damocles_test", "comm", "default", function() {
    damocles_test(pa[1, , drop = FALSE], tree, n_sim = 9)
  })
  degenerate_case("damocles_test", "comm", "all absent", function() {
    damocles_test(pa[1, , drop = FALSE] * 0, tree, n_sim = 9)
  })
  order_case("damocles_test", "comm", "species shuffled (observed statistics)",
             function() damocles_test(pa[1, , drop = FALSE], tree, n_sim = 9, gamma = 0.5,
                 mu = 0.3),
             function() damocles_test(pa[1, p_sp, drop = FALSE], tree, n_sim = 9, gamma = 0.5,
                                      mu = 0.3),
             function(r) unlist(lapply(unclass(r), function(p) {
               if (is.data.frame(p) && "observed" %in% names(p)) p$observed
             })))
  regime_list <- list(a = regime, b = clade_regimes(tree, list(fast = species[1])))
  degenerate_case("damocles_samples", "comm", "three communities", function() {
    damocles_samples(pa, tree, regimes = regime_list)
  })
  order_case("damocles_samples", "comm", "species shuffled",
             function() damocles_samples(pa, tree, regimes = regime_list),
             function() damocles_samples(pa[, p_sp], tree, regimes = regime_list),
             fingerprint)
  order_case("damocles_samples", "comm", "communities shuffled",
             function() damocles_samples(pa, tree, regimes = regime_list),
             function() damocles_samples(pa[3:1, ], tree, regimes = regime_list),
             fingerprint)
  degenerate_case("damocles_samples", "comm", "one community", function() {
    damocles_samples(pa[1, , drop = FALSE], tree, regimes = regime_list)
  })
  degenerate_case("damocles_samples", "comm", "a community with no species", function() {
    damocles_samples(replace(pa, cbind(1, 1:n_sp), 0), tree, regimes = regime_list)
  })
  degenerate_case("damocles_partition_test", "regimes", "default", function() {
    damocles_partition_test(pa, tree, regime, n_rand = 3)
  })
  degenerate_case("damocles_partition_test", "regimes", "one regime", function() {
    damocles_partition_test(pa, tree, rep("a", n_edge), n_rand = 3)
  })
  degenerate_case("simulate_damocles", "gamma", "per edge", function() {
    simulate_damocles(tree, gamma = covariate, mu = 0.3, n = 2)
  })
  degenerate_case("simulate_damocles", "tree", "two tips", function() {
    simulate_damocles(ape::keep.tip(tree, species[1:2]), 1, 1)
  })
  degenerate_case("simulate_damocles", "tree", "no branch lengths", function() {
    simulate_damocles(replace(tree, "edge.length", list(NULL)), 1, 1)
  })
  degenerate_case("simulate_damocles", "tree", "polytomy", function() {
    simulate_damocles(ape::compute.brlen(ape::stree(5), 1), 1, 1)
  })

  # clade_regimes(), paint_regimes(), random_regimes(), dr_rates()
  order_case("clade_regimes", "clades", "tips of the clade in another order",
             function() as.character(clade_regimes(tree, list(a = species[1:3]))),
             function() as.character(clade_regimes(tree, list(a = species[3:1]))))
  order_case("clade_regimes", "tree", "rotated tree: regimes of the same edges",
             function() as.character(clade_regimes(tree, list(a = cherry)))[edge_map],
             function() as.character(clade_regimes(tree_shuffled, list(a = cherry))))
  degenerate_case("clade_regimes", "clades", "tips that are not a clade", function() {
    clade_regimes(tree, list(a = species[c(1, n_sp)]))
  })
  degenerate_case("clade_regimes", "clades", "one tip", function() clade_regimes(tree,
      list(a = species[1])))
  degenerate_case("clade_regimes", "clades", "all tips", function() clade_regimes(tree,
      list(a = species)))
  degenerate_case("clade_regimes", "clades", "a tip that does not exist", function() {
    clade_regimes(tree, list(a = c(species[1], "nope")))
  })
  degenerate_case("clade_regimes", "clades", "nested clades", function() {
    clade_regimes(tree, list(a = species, b = species[1]))
  })
  degenerate_case("clade_regimes", "clades", "no names", function() clade_regimes(tree,
      list(species[1:2])))
  degenerate_case("clade_regimes", "clades", "node number as character", function() {
    clade_regimes(tree, list(a = as.character(n_sp + 2)))
  })
  degenerate_case("clade_regimes", "clades", "node number of a tip", function() {
    clade_regimes(tree, list(a = 1))
  })
  degenerate_case("clade_regimes", "clades", "the root", function() clade_regimes(tree,
      list(a = n_sp + 1)))
  degenerate_case("clade_regimes", "clades", "empty list", function() clade_regimes(tree, list()))
  degenerate_case("clade_regimes", "tree", "unrooted", function() {
    clade_regimes(ape::unroot(tree), list(a = species[1:2]))
  })
  degenerate_case("paint_regimes", "nodes", "a node number", function() paint_regimes(tree,
      n_sp + 2))
  degenerate_case("paint_regimes", "nodes", "a tip", function() paint_regimes(tree, 1))
  degenerate_case("paint_regimes", "nodes", "beyond the nodes", function() paint_regimes(tree, 99))
  degenerate_case("paint_regimes", "nodes", "none", function() paint_regimes(tree, integer()))
  degenerate_case("paint_regimes", "nodes", "the root", function() paint_regimes(tree, n_sp + 1))
  degenerate_case("random_regimes", "regimes", "from clade_regimes()", function() {
    random_regimes(tree, regime)
  })
  degenerate_case("random_regimes", "regimes", "one regime", function() {
    random_regimes(tree, rep("a", n_edge))
  })
  degenerate_case("random_regimes", "regimes", "wrong length", function() random_regimes(tree, "a"))
  degenerate_case("random_regimes", "regimes", "not clades (alternating edges)", function() {
    random_regimes(tree, rep(c("a", "b"), n_edge / 2))
  })
  order_case("dr_rates", "tree", "rotated tree, per tip", function() dr_rates(tree)[species],
             function() dr_rates(tree_shuffled)[species])
  order_case("dr_rates", "tree", "rotated tree, per edge",
             function() unname(dr_rates(tree, "edge"))[edge_map],
             function() unname(dr_rates(tree_shuffled, "edge")))
  degenerate_case("dr_rates", "tree", "two tips", function() dr_rates(ape::keep.tip(tree,
      species[1:2])))
  degenerate_case("dr_rates", "tree", "no branch lengths", function() {
    dr_rates(replace(tree, "edge.length", list(NULL)))
  })
  degenerate_case("dr_rates", "tree", "polytomy",
      function() dr_rates(ape::compute.brlen(ape::stree(5), 1)))
  degenerate_case("dr_rates", "tree", "zero-length branches", function() {
    dr_rates(replace(tree, "edge.length", list(tree$edge.length * 0)))
  })
  degenerate_case("dr_rates", "tree", "unrooted", function() dr_rates(ape::unroot(tree)))

  # histories of a discrete character: history_rates(state_rates), tip_history_metrics(),
  # arrival_ages(regions), region_pool(regions)
  history <- attempt(function() trait_mk(tree, q = 2, states = c("north", "south")))$value
  pick_edges <- function(tr) tr$edge.length
  order_case("history_rates", "state_rates", "shuffled, with names",
             function() history_rates(history, state_rates = c(north = 1, south = 5)),
             function() history_rates(history, state_rates = c(south = 5, north = 1)), fingerprint)
  degenerate_case("history_rates", "state_rates", "no names", function() {
    history_rates(history, state_rates = c(1, 5))
  })
  degenerate_case("history_rates", "state_rates", "a state missing", function() {
    history_rates(history, state_rates = c(north = 1))
  })
  degenerate_case("history_rates", "state_rates", "a state that does not exist", function() {
    history_rates(history, state_rates = c(north = 1, south = 2, west = 3))
  })
  degenerate_case("history_rates", "state_rates", "names repeated", function() {
    history_rates(history, state_rates = c(north = 1, north = 2))
  })
  degenerate_case("history_rates", "state_rates", "missing", function() history_rates(history))
  degenerate_case("history_rates", "history", "a phylo without history", function() {
    history_rates(tree, state_rates = c(north = 1, south = 5))
  })
  for (m in c("burst", "sympatry")) {
    degenerate_case("history_rates", "history", paste0("no change of state (", m, ")"), function() {
      history_rates(trait_mk(tree, q = 1e-9, states = c("north", "south")), model = m)
    })
    degenerate_case("history_rates", "history", paste0("default (", m, ")"), function() {
      history_rates(history, model = m)
    })
  }
  degenerate_case("tip_history_metrics", "history", "default",
      function() tip_history_metrics(history))
  degenerate_case("tip_history_metrics", "history", "no change of state", function() {
    tip_history_metrics(trait_mk(tree, q = 1e-9, states = c("north", "south")))
  })
  degenerate_case("tip_history_metrics", "history", "a phylo without history", function() {
    tip_history_metrics(tree)
  })
  order_case("tip_history_metrics", "history", "rotated tree: the same tips", function() {
    set.seed(5)
    h <- trait_mk(tree, q = 2, states = c("north", "south"))
    m <- tip_history_metrics(h)
    as.matrix(m[order(m[[1]]), vapply(m, is.numeric, TRUE)])
  }, function() {
    set.seed(5)
    h <- trait_mk(tree, q = 2, states = c("north", "south"))
    # the same history with its tips renumbered: write and read it again
    h2 <- ape::rotateConstr(h, rev(h$tip.label))
    m <- tip_history_metrics(h)
    as.matrix(m[order(m[[1]]), vapply(m, is.numeric, TRUE)])
  })
  regions <- stats::setNames(rep(c("north", "south"), each = n_site / 2), sites)
  pick_aa <- function(r) r[sites, species]
  order_case("arrival_ages", "regions", "shuffled, with names",
             function() arrival_ages(history, comm, regions),
             function() arrival_ages(history, comm, regions[p_site]), pick_aa)
  order_case("arrival_ages", "regions", "factor, shuffled, with names",
             function() arrival_ages(history, comm, regions),
             function() arrival_ages(history, comm, factor(regions)[p_site]), pick_aa)
  order_case("arrival_ages", "x", "sites shuffled, regions named",
             function() arrival_ages(history, comm, regions),
             function() arrival_ages(history, comm[p_site, ], regions), pick_aa)
  order_case("arrival_ages", "x", "species shuffled",
             function() arrival_ages(history, comm, regions),
             function() arrival_ages(history, comm[, p_sp], regions), pick_aa)
  degenerate_case("arrival_ages", "regions", "names of other sites", function() {
    arrival_ages(history, comm, stats::setNames(regions, paste0("q", 1:n_site)))
  })
  degenerate_case("arrival_ages", "regions", "a region that is not a state", function() {
    arrival_ages(history, comm, replace(regions, 1, "west"))
  })
  degenerate_case("arrival_ages", "regions", "wrong length", function() {
    arrival_ages(history, comm, regions[-1])
  })
  degenerate_case("arrival_ages", "regions", "NA", function() {
    arrival_ages(history, comm, replace(regions, 1, NA))
  })
  degenerate_case("arrival_ages", "x", "species not in the history", function() {
    arrival_ages(history, `colnames<-`(comm, letters[1:n_sp]), regions)
  })
  degenerate_case("arrival_ages", "x", "unnamed sites, named regions", function() {
    arrival_ages(history, `rownames<-`(comm, NULL), regions)
  })
  order_case("region_pool", "regions", "shuffled, with names: the pool of each named site",
             function() region_pool(history, regions)[sites, species],
             function() region_pool(history, regions[p_site])[sites, species])
  degenerate_case("region_pool", "regions", "a region that is not a state", function() {
    region_pool(history, replace(regions, 1, "west"))
  })
  degenerate_case("region_pool", "regions", "NA", function() region_pool(history, replace(regions,
      1, NA)))
  degenerate_case("region_pool", "regions", "factor", function() region_pool(history,
      factor(regions)))
  degenerate_case("region_pool", "regions", "zero length", function() region_pool(history,
      character()))
}

# G. Traits on trees, niches and assembly ----
# =================================================================================================
if (section("G")) {
  n_edge <- nrow(tree$edge)
  cw <- ape::reorder.phylo(tree, "cladewise")
  regimes <- paint_regimes(tree, n_sp + 2)
  reg_names <- unique(as.character(regimes))
  theta <- stats::setNames(c(0, 10), reg_names)
  tips <- function(m) as.matrix(m)[species, , drop = FALSE]
  order_case("trait_ou", "theta", "named by regime, shuffled",
             function() trait_ou(tree, alpha = 1, theta = theta, regimes = regimes),
             function() trait_ou(tree, alpha = 1, theta = rev(theta), regimes = regimes), tips)
  order_case("trait_ou", "theta", "matrix with regimes as row names, shuffled",
             function() trait_ou(tree, 2, alpha = 1, theta = cbind(theta, theta * 2),
                                 regimes = regimes),
             function() trait_ou(tree, 2, alpha = 1, theta = cbind(theta, theta * 2)[2:1, ],
                                 regimes = regimes), tips)
  order_case("trait_ou", "sigma2", "named by regime, shuffled",
             function() trait_ou(tree, alpha = 1, sigma2 = c(theta + 1), regimes = regimes),
             function() trait_ou(tree, alpha = 1, sigma2 = rev(theta + 1), regimes = regimes), tips)
  order_case("trait_ou", "regimes", "factor or character",
             function() trait_ou(tree, alpha = 1, theta = theta, regimes = as.character(regimes)),
             function() trait_ou(tree, alpha = 1, theta = theta, regimes = factor(regimes)), tips)
  degenerate_case("trait_ou", "theta", "a regime missing", function() {
    trait_ou(tree, alpha = 1, theta = theta[1], regimes = regimes)
  })
  degenerate_case("trait_ou", "theta", "two values without names, two regimes", function() {
    trait_ou(tree, alpha = 1, theta = unname(theta), regimes = regimes)
  })
  degenerate_case("trait_ou", "theta", "a regime that does not exist", function() {
    trait_ou(tree, alpha = 1, theta = c(theta, other = 3), regimes = regimes)
  })
  degenerate_case("trait_ou", "regimes", "wrong length", function() {
    trait_ou(tree, alpha = 1, regimes = regimes[-1])
  })
  degenerate_case("trait_ou", "regimes", "NA", function() {
    trait_ou(tree, alpha = 1, regimes = replace(as.character(regimes), 1, NA))
  })
  tree_makers <- list(
    trait_ou = function(tr) trait_ou(tr, alpha = 1),
    trait_bm = function(tr) trait_bm(tr),
    trait_mk = function(tr) trait_mk(tr, q = 1),
    trait_rates = function(tr) trait_rates(tr),
    species_traits = function(tr) species_traits(tr),
    phylo_probabilities = function(tr) phylo_probabilities(tr, mean = 0.3),
    phylo_eigenvectors = function(tr) phylo_eigenvectors(tr),
    dr_rates = function(tr) dr_rates(tr),
    competition_matrix = function(tr) competition_matrix(tr, "phylo"),
    simulate_logistic = function(tr) simulate_logistic(tr, logistic_gradients(1, 5)),
    node_contrasts = function(tr) node_contrasts(tr),
    plot_rates = function(tr) plot_rates(tr, rates = seq_len(nrow(tr$edge))))
  for (f in names(tree_makers)) {
    g <- tree_makers[[f]]
    degenerate_case(f, "tree", "two tips", function() g(ape::keep.tip(tree, species[1:2])))
    degenerate_case(f, "tree", "three tips", function() g(ape::keep.tip(tree, species[1:3])))
    degenerate_case(f, "tree", "polytomy", function() g(ape::compute.brlen(ape::stree(5), 1)))
    degenerate_case(f, "tree", "no branch lengths", function() {
      g(replace(tree, "edge.length", list(NULL)))
    })
    degenerate_case(f, "tree", "not ultrametric", function() {
      g(replace(tree, "edge.length", list(tree$edge.length * seq_len(n_edge))))
    })
    degenerate_case(f, "tree", "a zero-length internal branch", function() {
      g(replace(tree, "edge.length",
                list(replace(tree$edge.length, which(tree$edge[, 2] > n_sp)[1], 0))))
    })
    degenerate_case(f, "tree", "two sister tips at zero distance", function() {
      g(replace(tree, "edge.length",
                list(replace(tree$edge.length,
                             which(tree$edge[, 2] %in% match(cherry, tree$tip.label)), 0))))
    })
    degenerate_case(f, "tree", "negative branch length", function() {
      g(replace(tree, "edge.length", list(replace(tree$edge.length, 1, -1))))
    })
    degenerate_case(f, "tree", "NA branch length", function() {
      g(replace(tree, "edge.length", list(replace(tree$edge.length, 1, NA))))
    })
    degenerate_case(f, "tree", "unrooted", function() g(ape::unroot(tree)))
    degenerate_case(f, "tree", "repeated tip labels", function() {
      g(replace(tree, "tip.label", list(tree$tip.label[c(1, 1:(n_sp - 1))])))
    })
    degenerate_case(f, "tree", "postorder edges", function() g(ape::reorder.phylo(tree,
        "postorder")))
    degenerate_case(f, "tree", "singleton node", function() {
      g(ape::read.tree(text = "(((a:1,b:1):1):1,(c:2,d:2):1);"))
    })
    degenerate_case(f, "tree", "multiPhylo", function() g(c(tree, tree)))
    degenerate_case(f, "tree", "a number of species", function() g(5))
  }
  # the same tree with edges in postorder: results named by tip must not change
  for (f in c("trait_ou", "trait_bm", "species_traits", "phylo_probabilities",
              "phylo_eigenvectors", "dr_rates", "competition_matrix")) {
    g <- tree_makers[[f]]
    by_tip <- function(r) {
      if (is.data.frame(r)) r <- as.matrix(r)
      if (is.matrix(r) && identical(sort(rownames(r)), sort(species))) {
        r <- r[species, , drop = FALSE]
        if (identical(sort(colnames(r)), sort(species))) r <- r[, species]
        return(abs(r))
      }
      if (!is.null(names(r)) && identical(sort(names(r)), sort(species))) return(r[species])
      r
    }
    order_case(f, "tree", "edges in postorder", function() g(tree),
               function() g(ape::reorder.phylo(tree, "postorder")), by_tip,
               expected = if (f %in% c("trait_ou", "trait_bm", "species_traits",
                                       "phylo_probabilities")) "FA" else "ok")
  }
  degenerate_case("trait_mk", "edge_rates", "wrong length", function() {
    trait_mk(tree, q = 1, edge_rates = c(1, 2))
  })
  degenerate_case("trait_mk", "q", "matrix without names", function() {
    trait_mk(tree, q = matrix(1, 2, 2))
  })
  order_case("trait_mk", "q", "matrix with states as names, shuffled",
             function() trait_mk(tree, q = matrix(c(0, 1, 5, 0), 2, dimnames = list(c("a", "b"),
                                                                                  c("a", "b"))),
                                 states = c("a", "b"), root_state = "a")$states[species],
             function() trait_mk(tree, q = matrix(c(0, 5, 1, 0), 2, dimnames = list(c("b", "a"),
                                                                                  c("b", "a"))),
                                 states = c("a", "b"), root_state = "a")$states[species])
  order_case("trait_mk", "q", "rows named in one order and columns in another",
             function() trait_mk(tree, q = matrix(c(0, 1, 5, 0), 2, dimnames = list(c("a", "b"),
                                                                                  c("a", "b"))),
                                 states = c("a", "b"), root_state = "a")$states[species],
             function() trait_mk(tree, q = matrix(c(5, 0, 0, 1), 2, dimnames = list(c("a", "b"),
                                                                                  c("b", "a"))),
                                 states = c("a", "b"), root_state = "a")$states[species])
  degenerate_case("trait_rates", "edge_rates", "wrong length", function() {
    trait_rates(tree, edge_rates = c(1, 2))
  })
  degenerate_case("trait_rates", "edge_rates", "zero", function() {
    trait_rates(tree, edge_rates = rep(0, n_edge))
  })
  degenerate_case("trait_rates", "shift_edges", "beyond the edges", function() {
    trait_rates(tree, shift_edges = 99)
  })
  degenerate_case("plot_rates", "rates", "wrong length", function() plot_rates(tree, rates = 1:3))
  degenerate_case("plot_rates", "rates", "all NA", function() {
    ggplot2::ggplot_build(plot_rates(tree, rates = rep(NA_real_, n_edge)))
  })
  degenerate_case("plot_rates", "rates", "zero, on the log scale", function() {
    ggplot2::ggplot_build(plot_rates(tree, rates = c(0, seq_len(n_edge - 1))))
  })
  degenerate_case("plot_rates", "rates", "named by tip (dr_rates per tip)", function() {
    plot_rates(tree, rates = dr_rates(tree, "tip"))
  })

  # species_traits(optima, sigma, r_max): named by species or in their order
  opt <- stats::setNames(seq(10, 80, 10), tree$tip.label)
  st <- function(...) species_traits(tree, rescale_optima = FALSE, ...)
  by_sp <- function(d) as.matrix(d)[tree$tip.label, ]
  order_case("species_traits", "optima", "shuffled, with names", function() st(optima = opt),
             function() st(optima = opt[p_sp]), by_sp)
  order_case("species_traits", "optima", "one-column data frame, shuffled",
      function() st(optima = opt),
             function() st(optima = data.frame(o = opt)[p_sp, , drop = FALSE]), by_sp)
  order_case("species_traits", "optima", "one-column matrix, shuffled", function() st(optima = opt),
             function() st(optima = as.matrix(opt)[p_sp, , drop = FALSE]), by_sp)
  order_case("species_traits", "sigma", "shuffled, with names", function() st(sigma = opt),
             function() st(sigma = opt[p_sp]), by_sp)
  order_case("species_traits", "r_max", "shuffled, with names", function() st(r_max = opt),
             function() st(r_max = opt[p_sp]), by_sp)
  degenerate_case("species_traits", "optima", "names of other species", function() {
    st(optima = stats::setNames(opt, letters[1:n_sp]))
  })
  degenerate_case("species_traits", "optima", "names repeated", function() {
    st(optima = stats::setNames(opt, tree$tip.label[c(1, 1:7)]))
  })
  degenerate_case("species_traits", "optima", "some names empty", function() {
    st(optima = stats::setNames(opt, c(tree$tip.label[1:4], rep("", 4))))
  })
  degenerate_case("species_traits", "optima", "wrong length", function() st(optima = opt[-1]))
  degenerate_case("species_traits", "optima", "NA", function() st(optima = replace(opt, 1, NA)))
  degenerate_case("species_traits", "optima", "constant, rescaled", function() {
    species_traits(tree, optima = opt * 0 + 5)
  })
  degenerate_case("species_traits", "species", "a number: one species",
      function() species_traits(1))
  degenerate_case("species_traits", "species", "character names", function() {
    species_traits(c("a", "b", "c"))
  })

  # phylo_probabilities(mean, latent)
  latent <- stats::setNames(stats::rnorm(n_sp), tree$tip.label)
  pp <- function(...) phylo_probabilities(tree, ...)[tree$tip.label]
  order_case("phylo_probabilities", "latent", "shuffled, with names",
             function() pp(mean = 0.3, latent = latent),
             function() pp(mean = 0.3, latent = latent[p_sp]))
  order_case("phylo_probabilities", "latent", "one-column matrix, shuffled",
             function() pp(mean = 0.3, latent = latent),
             function() pp(mean = 0.3, latent = as.matrix(latent)[p_sp, , drop = FALSE]))
  degenerate_case("phylo_probabilities", "latent", "no names", function() {
    pp(mean = 0.3, latent = unname(latent))
  })
  degenerate_case("phylo_probabilities", "latent", "constant", function() {
    pp(mean = 0.3, latent = latent * 0)
  })
  degenerate_case("phylo_probabilities", "latent", "a tip missing", function() {
    pp(mean = 0.3, latent = latent[-1])
  })
  degenerate_case("phylo_probabilities", "latent", "NA", function() {
    pp(mean = 0.3, latent = replace(latent, 1, NA))
  })
  degenerate_case("phylo_probabilities", "mean", "0", function() pp(mean = 0))
  degenerate_case("phylo_probabilities", "mean", "1", function() pp(mean = 1))
  degenerate_case("phylo_probabilities", "mean", "one per tip", function() pp(mean = latent))

  # simulate_static(traits, env), growth_rates(env, traits), niche_correlation(traits, cor)
  tr8 <- species_traits(tree)
  site_env <- stats::setNames(seq(0, 100, length.out = n_site), sites)
  order_case("simulate_static", "traits", "rows shuffled",
             function() simulate_static(tr8, site_env, sampling = "expected")$abundance[,
                 rownames(tr8)],
             function() simulate_static(tr8[p_sp, ], site_env,
                                        sampling = "expected")$abundance[, rownames(tr8)])
  order_case("simulate_static", "env", "names kept as the sites",
             function() simulate_static(tr8, site_env, sampling = "expected")$abundance[sites, ],
             function() simulate_static(tr8, site_env[p_site],
                 sampling = "expected")$abundance[sites, ])
  order_case("simulate_static", "traits", "list of two gradients, the second with species shuffled",
             function() simulate_static(list(tr8, tr8), list(site_env, rev(site_env)),
                                        sampling = "expected"),
             function() simulate_static(list(tr8, tr8[p_sp, ]), list(site_env, rev(site_env)),
                                        sampling = "expected"), function(r) r$abundance)
  order_case("simulate_static", "env", "list of two gradients, the second with names shuffled",
             function() simulate_static(list(tr8, tr8), list(site_env, site_env^2 / 100),
                                        sampling = "expected"),
             function() simulate_static(list(tr8, tr8), list(site_env, (site_env^2 / 100)[p_site]),
                                        sampling = "expected"), function(r) r$abundance)
  degenerate_case("simulate_static", "traits", "one species", function() {
    simulate_static(tr8[1, ], site_env)
  })
  degenerate_case("simulate_static", "traits", "no row names", function() {
    simulate_static(`rownames<-`(tr8, NULL), site_env)
  })
  degenerate_case("simulate_static", "traits", "sigma zero", function() {
    simulate_static(transform(tr8, sigma = 0), site_env, sampling = "expected")
  })
  degenerate_case("simulate_static", "traits", "NA", function() {
    simulate_static(transform(tr8, optimum = replace(optimum, 1, NA)), site_env)
  })
  degenerate_case("simulate_static", "traits", "a matrix", function() {
    simulate_static(as.matrix(tr8), site_env)
  })
  degenerate_case("simulate_static", "env", "one site", function() simulate_static(tr8, 50))
  degenerate_case("simulate_static", "env", "NA", function() simulate_static(tr8, c(1, NA)))
  degenerate_case("simulate_static", "env", "zero length", function() simulate_static(tr8,
      numeric()))
  degenerate_case("simulate_static", "env", "character", function() simulate_static(tr8, "a"))
  order_case("growth_rates", "traits", "rows shuffled",
             function() growth_rates(site_env, tr8)[, rownames(tr8)],
             function() growth_rates(site_env, tr8[p_sp, ])[, rownames(tr8)])
  order_case("growth_rates", "env", "list of two axes, the second with names shuffled",
             function() growth_rates(list(site_env, site_env^2 / 100), list(tr8, tr8)),
             function() growth_rates(list(site_env, (site_env^2 / 100)[p_site]), list(tr8, tr8)))
  order_case("growth_rates", "traits", "list of two axes, the second with species shuffled",
             function() growth_rates(list(site_env, rev(site_env)), list(tr8, tr8)),
             function() growth_rates(list(site_env, rev(site_env)), list(tr8, tr8[p_sp, ])))
  degenerate_case("growth_rates", "env", "one site", function() growth_rates(50, tr8))
  degenerate_case("growth_rates", "env", "NA", function() growth_rates(c(1, NA), tr8))
  degenerate_case("growth_rates", "traits", "one species", function() growth_rates(site_env, tr8[1,
      ]))
  degenerate_case("growth_rates", "traits", "column missing", function() {
    growth_rates(site_env, tr8[, 1:2])
  })
  degenerate_case("growth_rates", "traits", "sigma zero", function() {
    growth_rates(site_env, transform(tr8, sigma = 0))
  })
  cors <- stats::setNames(lapply(seq_len(n_sp), function(i) {
    matrix(c(1, i / 10, i / 10, 1), 2)
  }), rownames(tr8))
  order_case("niche_correlation", "cor", "list named by species, shuffled",
             function() growth_rates(list(site_env, rev(site_env)),
                                     niche_correlation(list(tr8, tr8), cors)),
             function() growth_rates(list(site_env, rev(site_env)),
                                     niche_correlation(list(tr8, tr8), cors[p_sp])))
  order_case("niche_correlation", "traits", "second axis with species shuffled",
             function() growth_rates(list(site_env, rev(site_env)),
                                     niche_correlation(list(tr8, tr8), cors)),
             function() growth_rates(list(site_env, rev(site_env)),
                                     niche_correlation(list(tr8, tr8[p_sp, ]), cors)))
  degenerate_case("niche_correlation", "cor", "list without names", function() {
    niche_correlation(list(tr8, tr8), unname(cors))
  })
  degenerate_case("niche_correlation", "cor", "a species missing", function() {
    niche_correlation(list(tr8, tr8), cors[-1])
  })
  degenerate_case("niche_correlation", "cor", "correlation of 1", function() {
    niche_correlation(list(tr8, tr8), matrix(1, 2, 2))
  })
  degenerate_case("niche_correlation", "traits", "one axis", function() {
    niche_correlation(list(tr8), matrix(1, 1, 1))
  })

  # assemble_community(traits, trait_cov), competition_matrix(traits)
  tm <- matrix(stats::rnorm(n_sp * 2), n_sp, 2, dimnames = list(species, c("a", "b")))
  for (rule in c("limiting_similarity", "filtering", "neutral")) {
    ac <- function(tr, ...) assemble_community(tr, 4, rule = rule, optimum = c(0, 0), ...)
    order_case("assemble_community", "traits", paste0("rows shuffled (", rule, ")"),
               function() ac(tm), function() ac(tm[p_sp, ]),
               function(r) sort(as.character(unlist(r[vapply(r, is.character, TRUE)]))),
               expected = if (rule == "filtering") "ok" else "FA")
    degenerate_case("assemble_community", "traits", paste0("no names (", rule, ")"),
                    function() ac(unname(tm)))
    degenerate_case("assemble_community", "traits", paste0("size = all species (", rule, ")"),
                    function() assemble_community(tm, n_sp, rule = rule, optimum = c(0, 0)))
    degenerate_case("assemble_community", "traits", paste0("size = 1 (", rule, ")"),
                    function() assemble_community(tm, 1, rule = rule, optimum = c(0, 0)))
    degenerate_case("assemble_community", "traits", paste0("identical species (", rule, ")"),
                    function() ac(tm * 0))
    degenerate_case("assemble_community", "traits", paste0("NA (", rule, ")"),
                    function() ac(replace(tm, 1, NA)))
    degenerate_case("assemble_community", "traits", paste0("data frame (", rule, ")"),
                    function() ac(as.data.frame(tm)))
    degenerate_case("assemble_community", "traits", paste0("named vector (", rule, ")"),
                    function() assemble_community(tm[, 1], 4, rule = rule, optimum = 0))
  }
  order_case("assemble_community", "trait_cov", "named, traits in another order",
             function() assemble_community(tm, 4, "filtering", optimum = c(0, 0),
                                           distance = "mahalanobis",
                                           trait_cov = matrix(c(1, 0.5, 0.5, 9), 2,
                                                              dimnames = list(c("a", "b"),
                                                                              c("a", "b")))),
             function() assemble_community(tm, 4, "filtering", optimum = c(0, 0),
                                           distance = "mahalanobis",
                                           trait_cov = matrix(c(9, 0.5, 0.5, 1), 2,
                                                              dimnames = list(c("b", "a"),
                                                                              c("b", "a")))),
             function(r) sort(as.character(unlist(r[vapply(r, is.character, TRUE)]))))
  order_case("assemble_community", "optimum", "named, traits in another order",
             function() assemble_community(tm, 4, "filtering", optimum = c(a = -1, b = 1)),
             function() assemble_community(tm, 4, "filtering", optimum = c(b = 1, a = -1)),
             function(r) sort(as.character(unlist(r[vapply(r, is.character, TRUE)]))))
  cm <- function(...) competition_matrix(tree, "trait", ...)
  order_case("competition_matrix", "traits", "rows shuffled, with names",
             function() cm(traits = tr8)[rownames(tr8), rownames(tr8)],
             function() cm(traits = tr8[p_sp, ])[rownames(tr8), rownames(tr8)])
  degenerate_case("competition_matrix", "traits", "no names",
      function() cm(traits = `rownames<-`(tr8, NULL)))
  degenerate_case("competition_matrix", "traits", "names of other species", function() {
    cm(traits = `rownames<-`(tr8, letters[1:n_sp]))
  })
  degenerate_case("competition_matrix", "traits", "constant", function() cm(traits = transform(tr8,
      optimum = 1)))
  degenerate_case("competition_matrix", "traits", "NA", function() cm(traits = transform(tr8,
      optimum = replace(optimum, 1, NA))))
  degenerate_case("competition_matrix", "species", "one species", function() competition_matrix(1))
  degenerate_case("competition_matrix", "species", "type = 'phylo' with a number", function() {
    competition_matrix(5, "phylo")
  })

  # rate_matrix(), genetic_matrices(), critical_rate()
  order_case("rate_matrix", "scale", "named by regime, shuffled",
             function() rate_matrix(c(1, 2), 0.3, "proportional", scale = c(a = 1, b = 3))[c("a",
                 "b")],
             function() rate_matrix(c(1, 2), 0.3, "proportional", scale = c(b = 3, a = 1))[c("a",
                 "b")],
             function(r) lapply(r, unclass))
  order_case("rate_matrix", "variance", "named list of regimes, shuffled",
             function() rate_matrix(list(a = c(1, 2), b = c(3, 4)), 0.3, "correlation")[c("a",
                 "b")],
             function() rate_matrix(list(b = c(3, 4), a = c(1, 2)), 0.3, "correlation")[c("a",
                 "b")],
             function(r) lapply(r, unclass))
  degenerate_case("rate_matrix", "scale", "no names", function() {
    rate_matrix(c(1, 2), 0.3, "proportional", scale = c(1, 3))
  })
  degenerate_case("rate_matrix", "correlation", "1", function() rate_matrix(c(1, 2), 1))
  degenerate_case("rate_matrix", "correlation", "not positive definite", function() {
    rate_matrix(c(1, 1, 1), matrix(c(1, 0.9, -0.9, 0.9, 1, 0.9, -0.9, 0.9, 1), 3))
  })
  degenerate_case("rate_matrix", "variance", "zero", function() rate_matrix(c(0, 0), 0))
  degenerate_case("rate_matrix", "variance", "one trait", function() rate_matrix(1))
  degenerate_case("rate_matrix", "variance", "NA", function() rate_matrix(c(1, NA)))
  degenerate_case("genetic_matrices", "species", "one species", function() genetic_matrices(1))
  degenerate_case("genetic_matrices", "species", "names", function() {
    genetic_matrices(c("b", "a"), family = "independent")
  })
  degenerate_case("genetic_matrices", "P", "named, traits in another order", function() {
    genetic_matrices(2, P = matrix(c(1, 0.2, 0.2, 4), 2, dimnames = list(c("y", "x"), c("y", "x"))))
  })
  degenerate_case("genetic_matrices", "heritability", "0", function() {
    genetic_matrices(2, heritability = 0)
  })
  degenerate_case("loci_effects_for_G", "G0", "one trait", function() loci_effects_for_G(1, 5))
  degenerate_case("loci_effects_for_G", "G0", "singular", function() {
    loci_effects_for_G(matrix(1, 2, 2), 5)
  })
  degenerate_case("loci_effects_for_G", "G0", "zero", function() loci_effects_for_G(matrix(0, 2,
      2), 5))
  degenerate_case("loci_effects_for_G", "n_loci", "fewer loci than traits", function() {
    loci_effects_for_G(diag(3), 1)
  })

  # plot_traits(x, tree, regimes, colours): x named by tip
  x2 <- attempt(function() trait_ou(tree, 2, alpha = 1, theta = theta, regimes = regimes))$value
  order_case("plot_traits", "x", "rows shuffled, with names", function() plot_traits(x2, tree),
             function() plot_traits(structure(x2[sample(nrow(x2)), ], nodes = attr(x2, "nodes")),
                 tree),
             fingerprint)
  order_case("plot_traits", "tree", "tips and edges in another order", function() plot_traits(x2,
      tree),
             function() plot_traits(x2, tree_shuffled), fingerprint)
  degenerate_case("plot_traits", "x", "no row names", function() plot_traits(unname(x2), tree))
  degenerate_case("plot_traits", "x", "a tip missing", function() plot_traits(x2[-1, ], tree))
  degenerate_case("plot_traits", "x", "one trait", function() {
    plot_traits(x2[, 1, drop = FALSE], tree, traits = 1)
  })
  degenerate_case("plot_traits", "regimes", "wrong length", function() {
    plot_traits(x2, tree, regimes = regimes[-1])
  })
  order_case("plot_traits", "colours", "named by regime, shuffled",
             function() plot_traits(x2, tree, regimes = regimes,
                                    colours = stats::setNames(c("red", "blue"), reg_names)),
             function() plot_traits(x2, tree, regimes = regimes,
                                    colours = stats::setNames(c("blue", "red"), rev(reg_names))),
             function(p) {
               d <- ggplot2::ggplot_build(p)$data
               sort(unlist(lapply(d, function(l) paste(round(l$x, 5), l$colour))))
             })
}

# H. Landscapes, rivers, environments, folds, and analyses of simulations ----
# =================================================================================================
if (section("H")) {
  set.seed(4)
  net <- river_network(12)
  river <- landscape_river(net)
  n_r <- length(river$env)
  weights <- stats::setNames(stats::runif(n_r, 1, 5), paste0("site", seq_len(n_r)))
  rc <- function(...) river_covariance(river, ...)
  order_case("river_covariance", "tail_up", "named sill and range, in the other order",
             function() rc(tail_up = c(sill = 2, range = 5)),
             function() rc(tail_up = c(range = 5, sill = 2)))
  order_case("river_covariance", "tail_down", "named sill and range, in the other order",
             function() rc(tail_down = c(sill = 2, range = 5)),
             function() rc(tail_down = c(range = 5, sill = 2)))
  order_case("river_covariance", "euclidean", "named sill and range, in the other order",
             function() rc(euclidean = c(sill = 2, range = 5)),
             function() rc(euclidean = c(range = 5, sill = 2)))
  order_case("river_covariance", "weights", "one value per site, named by site, shuffled",
             function() rc(tail_up = c(2, 5), weights = weights),
             function() rc(tail_up = c(2, 5), weights = weights[sample(n_r)]))
  degenerate_case("river_covariance", "tail_up", "one name only", function() {
    rc(tail_up = c(sill = 2, 5))
  })
  degenerate_case("river_covariance", "tail_up", "other names", function() rc(tail_up = c(a = 2,
      b = 5)))
  degenerate_case("river_covariance", "tail_up", "range 0", function() rc(tail_up = c(2, 0)))
  degenerate_case("river_covariance", "tail_up", "one number", function() rc(tail_up = 2))
  degenerate_case("river_covariance", "landscape", "no component", function() rc())
  degenerate_case("river_covariance", "landscape", "a grid", function() {
    river_covariance(land, tail_up = c(2, 5))
  })
  degenerate_case("river_covariance", "weights", "wrong length", function() {
    rc(tail_up = c(2, 5), weights = 1:3)
  })
  degenerate_case("river_covariance", "weights", "zero", function() {
    rc(tail_up = c(2, 5), weights = weights * 0)
  })
  order_case("river_floods", "size", "one value per site, named by site, shuffled",
             function() river_floods(river, 20, period = 5, size = weights),
             function() river_floods(river, 20, period = 5, size = weights[sample(n_r)]))
  degenerate_case("river_floods", "size", "wrong length", function() {
    river_floods(river, 20, period = 5, size = 1:3)
  })
  degenerate_case("river_floods", "landscape", "a grid", function() river_floods(land, 20,
      period = 5))
  degenerate_case("river_floods", "period", "longer than the run", function() {
    river_floods(river, 20, period = 50)
  })
  degenerate_case("river_network", "n_sites", "1", function() river_network(1))
  degenerate_case("river_network", "n_sites", "2", function() river_network(2))
  degenerate_case("landscape_river", "network", "one site",
      function() landscape_river(river_network(1)))
  degenerate_case("landscape_river", "env", "wrong length", function() landscape_river(net,
      env = 1:3))
  degenerate_case("env_river", "landscape", "default", function() env_river(river, 5))
  degenerate_case("env_river", "landscape", "a grid", function() env_river(land, 5))

  # landscape_matrix(dispersal, env, coords, dist), landscape_points(coords, env)
  disp <- land$dispersal
  dimnames(disp) <- list(sites16, sites16)
  env16 <- stats::setNames(land$env, sites16)
  xy16 <- `rownames<-`(land$coords, sites16)
  pick_land <- function(l) list(unname(l$env), unname(l$dispersal), unname(as.matrix(l$coords)))
  order_case("landscape_matrix", "env", "shuffled, with names; dispersal named too",
             function() landscape_matrix(disp, env16, xy16),
             function() landscape_matrix(disp, env16[p16], xy16), pick_land)
  order_case("landscape_matrix", "coords", "shuffled, with names; dispersal named too",
             function() landscape_matrix(disp, env16, xy16),
             function() landscape_matrix(disp, env16, xy16[p16, ]), pick_land)
  order_case("landscape_matrix", "dispersal", "rows and columns named in different orders",
             function() landscape_matrix(disp, env16),
             function() landscape_matrix(disp[p16, ], env16),
             function(l) unname(l$dispersal)[order(rownames(l$dispersal) %||% seq_len(16)), ])
  degenerate_case("landscape_matrix", "dispersal", "not square", function() {
    landscape_matrix(disp[-1, ], env16)
  })
  degenerate_case("landscape_matrix", "dispersal", "one site",
      function() landscape_matrix(matrix(1), 5))
  degenerate_case("landscape_matrix", "dispersal", "NA", function() {
    landscape_matrix(replace(disp, 2, NA), env16)
  })
  degenerate_case("landscape_matrix", "dispersal", "rows that do not add to 1", function() {
    landscape_matrix(disp * 2, env16)
  })
  degenerate_case("landscape_matrix", "env", "wrong length", function() landscape_matrix(disp,
      env16[-1]))
  degenerate_case("landscape_matrix", "env", "data frame of two axes", function() {
    landscape_matrix(disp, data.frame(a = env16, b = rev(env16)))
  })
  order_case("landscape_points", "env", "shuffled, with names; coords named too",
             function() landscape_points(xy16, env16, disp_scale = 2),
             function() landscape_points(xy16, env16[p16], disp_scale = 2), pick_land)
  degenerate_case("landscape_points", "coords", "one site", function() {
    landscape_points(xy16[1, , drop = FALSE], 5, disp_scale = 2)
  })
  degenerate_case("landscape_points", "coords", "two sites at one place", function() {
    landscape_points(xy16[c(1, 1, 2), ], 1:3, disp_scale = 2)
  })
  degenerate_case("landscape_points", "coords", "NA", function() {
    landscape_points(replace(xy16, 1, NA), env16, disp_scale = 2)
  })
  degenerate_case("landscape_points", "coords", "three columns", function() {
    landscape_points(cbind(xy16, 1), env16, disp_scale = 2)
  })
  degenerate_case("landscape_points", "coords", "tibble", function() {
    landscape_points(tibble::as_tibble(xy16), unname(env16), disp_scale = 2)
  })
  degenerate_case("landscape_points", "env", "wrong length", function() {
    landscape_points(xy16, env16[-1], disp_scale = 2)
  })
  degenerate_case("landscape_points", "env", "NA", function() {
    landscape_points(xy16, replace(env16, 1, NA), disp_scale = 2)
  })
  degenerate_case("landscape_grid", "side", "1", function() landscape_grid(1))
  degenerate_case("landscape_implicit", "n_sites", "1", function() landscape_implicit(1))
  degenerate_case("dispersal_kernel", "dist", "one site", function() dispersal_kernel(matrix(0), 1))
  degenerate_case("dispersal_kernel", "dist", "a dist object", function() {
    dispersal_kernel(stats::dist(xy16), 1)
  })
  degenerate_case("dispersal_kernel", "dist", "NA", function() {
    dispersal_kernel(replace(as.matrix(stats::dist(xy16)), 2, NA), 1)
  })
  degenerate_case("dispersal_kernel", "dist", "not symmetric", function() {
    dispersal_kernel(matrix(c(0, 1, 2, 0), 2), 1)
  })
  degenerate_case("dispersal_kernel", "scale", "0", function() {
    dispersal_kernel(as.matrix(stats::dist(xy16)), 0)
  })
  order_case("kernel_sigma", "dist", "named, rows and columns shuffled together",
             function() kernel_sigma(disp, as.matrix(stats::dist(xy16))),
             function() kernel_sigma(disp, as.matrix(stats::dist(xy16))[p16, p16]))
  degenerate_case("kernel_sigma", "kernel", "identity (no dispersal)", function() {
    kernel_sigma(diag(16), as.matrix(stats::dist(xy16)))
  })
  degenerate_case("kernel_sigma", "dist", "other size", function() {
    kernel_sigma(disp, as.matrix(stats::dist(xy16))[-1, -1])
  })

  # environments over time: env named by site
  for (f in c("env_over_time", "env_seasonal", "env_pulse")) {
    g <- switch(f,
                env_over_time = function(env) env_over_time(env, 6),
                env_seasonal = function(env) env_seasonal(env, 6, period = 3, amplitude = 2),
                env_pulse = function(env) env_pulse(env, 6, sites = 1:2, start = 2, value = 0))
    order_case(f, "env", "names of the sites kept in the rows", function() rownames(g(env16)),
               function() sites16)
    degenerate_case(f, "env", "one site", function() g(5))
    degenerate_case(f, "env", "NA", function() g(replace(env16, 1, NA)))
    degenerate_case(f, "env", "zero length", function() g(numeric()))
    degenerate_case(f, "env", "character", function() g(letters[1:3]))
    degenerate_case(f, "env", "a landscape", function() g(land))
    degenerate_case(f, "env", "a matrix of sites x steps", function() g(matrix(1:12, 4)))
  }
  order_case("env_pulse", "sites", "by name or by position",
             function() env_pulse(env16, 6, sites = 1:2, start = 2, value = 0),
             function() env_pulse(env16, 6, sites = sites16[1:2], start = 2, value = 0))
  order_case("env_pulse", "value", "one per disturbed site, named by site, shuffled",
             function() env_pulse(env16, 6, sites = 1:2, start = 2,
                                  value = stats::setNames(c(-5, 500), sites16[1:2])),
             function() env_pulse(env16, 6, sites = 1:2, start = 2,
                                  value = stats::setNames(c(500, -5), sites16[2:1])))
  degenerate_case("env_pulse", "sites", "beyond the sites", function() {
    env_pulse(env16, 6, sites = 99, start = 2, value = 0)
  })
  degenerate_case("env_pulse", "sites", "logical of another length", function() {
    env_pulse(env16, 6, sites = c(TRUE, FALSE), start = 2, value = 0)
  })
  degenerate_case("env_pulse", "start", "after the end", function() {
    env_pulse(env16, 6, sites = 1, start = 9, value = 0)
  })

  # spatial_folds(coords), fold_summarise(folds)
  order_case("spatial_folds", "coords", "rows shuffled: the fold of each named site",
             function() spatial_folds(xy16, k = 4)[sites16],
             function() spatial_folds(xy16[p16, ], k = 4)[sites16],
             function(f) if (is.null(names(f))) "no names" else as.vector(table(f)))
  order_case("spatial_folds", "coords", "matrix or data frame", function() spatial_folds(xy16,
      k = 4),
             function() spatial_folds(as.data.frame(xy16), k = 4), unname)
  degenerate_case("spatial_folds", "coords", "fewer sites than folds", function() {
    spatial_folds(xy16[1:3, ], k = 5)
  })
  degenerate_case("spatial_folds", "coords", "all sites at one place", function() {
    spatial_folds(xy16 * 0, k = 4)
  })
  degenerate_case("spatial_folds", "coords", "one column", function() {
    spatial_folds(xy16[, 1, drop = FALSE], k = 4)
  })
  degenerate_case("spatial_folds", "coords", "NA", function() spatial_folds(replace(xy16, 1, NA),
      k = 4))
  degenerate_case("spatial_folds", "coords", "a landscape", function() spatial_folds(land, k = 4))
  md16 <- attempt(function() mc_data(`rownames<-`(sim$abundance, sites16), sim$tree,
                                     env = env16, coords = xy16))$value
  folds <- attempt(function() spatial_folds(xy16, k = 4))$value
  fs <- function(folds) fold_summarise(folds, summarise = function(x, shared) {
    c(n = nrow(x$comm), total = sum(x$comm))
  })(md16, NULL)
  degenerate_case("fold_summarise", "folds", "from spatial_folds()", function() fs(folds))
  order_case("fold_summarise", "folds", "named by site, shuffled",
             function() fs(stats::setNames(folds, sites16)),
             function() fs(stats::setNames(folds, sites16)[p16]), fingerprint)
  degenerate_case("fold_summarise", "folds", "one fold", function() fs(rep(1, 16)))
  degenerate_case("fold_summarise", "folds", "wrong length", function() fs(folds[-1]))
  degenerate_case("fold_summarise", "folds", "NA", function() fs(replace(folds, 1, NA)))
  degenerate_case("fold_summarise", "folds", "character labels", function() fs(letters[folds]))
  degenerate_case("fold_summarise", "folds", "a fold with every site but one", function() {
    fs(c(2, rep(1, 15)))
  })

  # sample_individuals(): per-site and per-species arguments named
  sp_sim <- colnames(sim$abundance)
  si_sim <- rownames(sim$abundance)
  la <- stats::setNames(seq(0, 0.7, 0.1), sp_sim)
  pick_ind <- function(d) d[order(d$site, d$species, d$individual), "trait"]
  si <- function(...) sample_individuals(sim, n = 3, ...)
  for (a in c("local_adaptation", "population_sd", "intraspecific_sd", "founder_sd",
              "monopolization", "gene_flow")) {
    more <- if (a == "gene_flow") list(founder_sd = 1) else list()
    order_case("sample_individuals", a, "one per species, named, shuffled",
               function() do.call(si, c(stats::setNames(list(la), a), more)),
               function() do.call(si, c(stats::setNames(list(la[p_sp]), a), more)), pick_ind)
    degenerate_case("sample_individuals", a, "names of other species", function() {
      do.call(si, c(stats::setNames(list(stats::setNames(la, letters[1:n_sp])), a), more))
    })
    degenerate_case("sample_individuals", a, "wrong length", function() {
      do.call(si, c(stats::setNames(list(la[-1]), a), more))
    })
  }
  session <- stats::setNames(rep(c("a", "b"), 8), si_sim)
  order_case("sample_individuals", "session", "one label per site, named, shuffled",
             function() si(session_sd = 5, session = session),
             function() si(session_sd = 5, session = session[p16]), pick_ind)
  degenerate_case("sample_individuals", "session", "names of other sites", function() {
    si(session_sd = 5, session = stats::setNames(session, paste0("q", 1:16)))
  })
  degenerate_case("sample_individuals", "x", "a community matrix", function() {
    sample_individuals(comm, n = 3)
  })
  degenerate_case("sample_individuals", "x", "an empty community", function() {
    s0 <- sim
    s0$abundance[] <- 0L
    sample_individuals(s0, n = 3)
  })
  degenerate_case("sample_individuals", "n", "Inf", function() sample_individuals(sim, n = Inf))
  degenerate_case("sample_individuals", "step", "not recorded", function() {
    sample_individuals(sim, n = 3, step = 7)
  })
  order_case("sample_individuals", "env", "one per site, named, shuffled",
             function() sample_individuals(sim, n = 3, env = stats::setNames(land$env, si_sim)),
             function() sample_individuals(sim, n = 3, env = stats::setNames(land$env,
                 si_sim)[p16]),
             function(d) unique(d[, c("site", "env")])$env)

  # turnover_rates(x, tree), partner_turnover(), food_web_rates(levels), trophic_stats(levels)
  degenerate_case("turnover_rates", "x", "ecological simulation", function() turnover_rates(sim))
  degenerate_case("turnover_rates", "tree", "another tree", function() {
    turnover_rates(sim, tree = ape::rcoal(n_sp))
  })
  order_case("turnover_rates", "tree", "tips and edges in another order: rate of each tip edge",
             function() turnover_rates(sim), function() turnover_rates(sim, reorder_tree(sim$tree)),
             fingerprint)
  levels8 <- stats::setNames(rep(c("R", "N", "P", "R"), 2), tree$tip.label)
  order_case("food_web_rates", "levels", "named by tip, shuffled",
             function() food_web_rates(food_web_dynamics(seq(0, 20, 1), init = c(R = 50, N = 1,
                 P = 0.5)), tree, levels8),
             function() food_web_rates(food_web_dynamics(seq(0, 20, 1), init = c(R = 50, N = 1,
                 P = 0.5)), tree, levels8[p_sp]),
             fingerprint)
  degenerate_case("food_web_rates", "levels", "names of other tips", function() {
    food_web_rates(food_web_dynamics(seq(0, 20, 1), init = c(R = 50, N = 1, P = 0.5)), tree,
        stats::setNames(levels8, letters[1:8]))
  })
  degenerate_case("food_web_rates", "levels", "a level that does not exist", function() {
    food_web_rates(food_web_dynamics(seq(0, 20, 1), init = c(R = 50, N = 1, P = 0.5)), tree,
        replace(levels8, 1, "X"))
  })
  degenerate_case("food_web_rates", "levels", "wrong length", function() {
    food_web_rates(food_web_dynamics(seq(0, 20, 1), init = c(R = 50, N = 1, P = 0.5)), tree,
        levels8[-1])
  })
  degenerate_case("food_web_rates", "levels", "factor", function() {
    food_web_rates(food_web_dynamics(seq(0, 20, 1), init = c(R = 50, N = 1, P = 0.5)), tree,
        factor(levels8))
  })
  lv <- stats::setNames(rep(c(1, 1, 2, 3), 2), species)
  order_case("trophic_stats", "levels", "named by species, shuffled",
             function() trophic_stats(comm, lv), function() trophic_stats(comm, lv[p_sp]),
             fingerprint)
  order_case("trophic_stats", "x", "species shuffled", function() trophic_stats(comm, lv),
             function() trophic_stats(comm[, p_sp], lv), fingerprint)
  order_case("trophic_stats", "x", "sites shuffled", function() trophic_stats(comm, lv),
             function() trophic_stats(comm[p_site, ], lv), fingerprint)
  order_case("trophic_stats", "levels", "numbers or labels", function() trophic_stats(comm, lv),
             function() trophic_stats(comm, stats::setNames(c("a", "a", "b", "c")[c(1, 1, 3, 4, 1,
                 1, 3, 4)],
                                                             species)),
             fingerprint, expected = "FA")
  degenerate_case("trophic_stats", "levels", "no names", function() trophic_stats(comm, unname(lv)))
  degenerate_case("trophic_stats", "levels", "a species missing", function() trophic_stats(comm,
      lv[-1]))
  degenerate_case("trophic_stats", "levels", "names repeated", function() {
    trophic_stats(comm, stats::setNames(lv, species[c(1, 1:7)]))
  })
  degenerate_case("trophic_stats", "levels", "one level", function() trophic_stats(comm,
      lv * 0 + 1))
  degenerate_case("trophic_stats", "levels", "NA", function() trophic_stats(comm, replace(lv, 1,
      NA)))
  degenerate_case("trophic_stats", "x", "one site", function() trophic_stats(comm[1, ,
      drop = FALSE], lv))
  degenerate_case("trophic_stats", "x", "all zero", function() trophic_stats(comm * 0, lv))
  degenerate_case("trophic_stats", "x", "array of steps", function() {
    trophic_stats(sim$history, stats::setNames(lv, sp_sim))
  })
  degenerate_case("trophic_stats", "x", "NA", function() trophic_stats(replace(comm, 1, NA), lv))

  # dispersal_lineages(): per-species arguments, named by species or in their order
  sp3 <- c("b", "c", "a")
  alpha3 <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9) / 100, 3, dimnames = list(sp3, sp3))
  dl <- function(...) dispersal_lineages(sp3, propensity = c(0, 0.5), ...)
  order_case("dispersal_lineages", "alpha", "named, rows and columns shuffled together",
             function() dl(alpha = alpha3)$alpha,
             function() dl(alpha = alpha3[c(3, 1, 2), c(3, 1, 2)])$alpha)
  order_case("dispersal_lineages", "alpha", "names on the rows only, shuffled",
             function() dl(alpha = alpha3)$alpha,
             function() dl(alpha = `colnames<-`(alpha3[c(3, 1, 2), c(3, 1, 2)], NULL))$alpha)
  order_case("dispersal_lineages", "alpha", "rows named in one order, columns in another",
             function() dl(alpha = alpha3)$alpha,
             function() dl(alpha = alpha3[c(3, 1, 2), ])$alpha)
  for (a in c("mortality", "r", "seed_mean", "interference")) {
    v <- stats::setNames(c(0.1, 0.2, 0.3), sp3)
    order_case("dispersal_lineages", a, "one per species, named, shuffled",
               function() do.call(dl, stats::setNames(list(v), a))[[a]],
               function() do.call(dl, stats::setNames(list(v[c(3, 1, 2)]), a))[[a]])
    degenerate_case("dispersal_lineages", a, "names of other species", function() {
      do.call(dl, stats::setNames(list(stats::setNames(v, c("x", "y", "z"))), a))
    })
  }
  tr3 <- data.frame(optimum = c(10, 50, 90), sigma = 10, r_max = 5, row.names = sp3)
  order_case("dispersal_lineages", "traits", "rows shuffled, with names",
             function() dl(traits = tr3)$traits, function() dl(traits = tr3[c(3, 1, 2), ])$traits)
  order_case("dispersal_lineages", "initial", "columns shuffled, with names",
             function() dl(initial = matrix(1:6, 2, dimnames = list(NULL, sp3)))$initial,
             function() dl(initial = matrix(1:6, 2, dimnames = list(NULL, sp3))[, c(3, 1,
                 2)])$initial)
  order_case("dispersal_lineages", "attack", "named, rows and columns shuffled together",
             function() dl(attack = alpha3)$attack,
             function() dl(attack = alpha3[c(3, 1, 2), c(3, 1, 2)])$attack)
  order_case("dispersal_lineages", "propensity", "list named by species, shuffled",
             function() dispersal_lineages(sp3, list(b = 0, c = c(0, 1), a = c(0, 0.5,
                 1)))$propensity,
             function() dispersal_lineages(sp3, list(a = c(0, 0.5, 1), b = 0, c = c(0,
                 1)))$propensity)
  degenerate_case("dispersal_lineages", "species", "one species, one lineage", function() {
    dispersal_lineages("a", 0)
  })
  degenerate_case("dispersal_lineages", "species", "names repeated", function() {
    dispersal_lineages(c("a", "a"), c(0, 1))
  })
  degenerate_case("dispersal_lineages", "propensity", "list without names", function() {
    dispersal_lineages(sp3, list(0, 1, 0.5))
  })
  degenerate_case("dispersal_lineages", "propensity", "repeated values", function() {
    dispersal_lineages(sp3, c(0.5, 0.5))
  })

  # storage_effect() and coexistence_mechanisms(): env_time parallel to the sites and steps
  degenerate_case("coexistence_mechanisms", "steps", "given, without env_time", function() {
    coexistence_mechanisms(sim, steps = 20:60)
  })
  degenerate_case("adaptive_dynamics", "fitness", "constant fitness", function() {
    adaptive_dynamics(function(mutant, resident) 0)
  })
  degenerate_case("adaptive_dynamics", "fitness", "returns NA", function() {
    adaptive_dynamics(function(mutant, resident) NA_real_)
  })
  degenerate_case("adaptive_dynamics", "fitness", "one argument", function() {
    adaptive_dynamics(function(x) x)
  })
  degenerate_case("adaptive_dynamics", "n", "2", function() {
    adaptive_dynamics(function(mutant, resident) -(mutant - 0.5)^2 + (resident - 0.5)^2, n = 2)
  })
  degenerate_case("food_web_dynamics", "times", "one time", function() food_web_dynamics(0))
  degenerate_case("food_web_dynamics", "init", "names shuffled", function() {
    a <- food_web_dynamics(seq(0, 5, 1), init = c(R = 50, N = 0.1, P = 0))
    b <- food_web_dynamics(seq(0, 5, 1), init = c(P = 0, R = 50, N = 0.1))
    stopifnot(isTRUE(all.equal(fingerprint(a), fingerprint(b))))
    a
  })
  degenerate_case("food_web_dynamics", "traits", "names shuffled", function() {
    a <- food_web_dynamics(seq(0, 5, 1), traits = c(R = 10, N = 4, P = 1))
    b <- food_web_dynamics(seq(0, 5, 1), traits = c(P = 1, R = 10, N = 4))
    stopifnot(isTRUE(all.equal(fingerprint(a), fingerprint(b))))
    a
  })
  degenerate_case("food_web_dynamics", "V", "names shuffled", function() {
    a <- food_web_dynamics(seq(0, 5, 1), V = c(R = 0.1, N = 0.2, P = 0.3))
    b <- food_web_dynamics(seq(0, 5, 1), V = c(P = 0.3, R = 0.1, N = 0.2))
    stopifnot(isTRUE(all.equal(fingerprint(a), fingerprint(b))))
    a
  })
  degenerate_case("food_web_dynamics", "init", "no names", function() {
    food_web_dynamics(seq(0, 5, 1), init = c(50, 0.1, 0))
  })
}

# 9. What is already known, and the summary ----
# =================================================================================================
# Each rule is a regular expression on "fun | arg | case" and the code of the finding in the
# report of 2026-12-28 (A = wrong number in silence, B = internal error on plausible use, C =
# poor message or help, FA = false alarm: the relation asked here does not hold, see the note).
# A bad verdict that no rule covers is new. The rules of the findings fixed on that date (A1 to A6,
# B1 to B5, C1, C3 to C6 and C8) were taken out, so that one that comes back counts as new.
known <- matrix(c(
  "^node_test \\| biogeography \\| factor", "C9",
  "^nested_variance \\| individuals \\| trait as (character|factor)", "C9",
  "^trait_flex \\| env \\| factor predictor with one level", "C9",
  "^trait_change \\| x \\| a matrix", "C9",
  "\\| (individuals|x) \\| zero rows", "C10",
  "^(damocles_loglik \\| comm \\| zero rows|region_pool \\| regions \\| zero length)", "C10",
  "^phylo_vector \\| site_permutations \\| zero rows", "C10",
  "\\| individuals \\| (trait all NA|infinite trait)", "C11",
  "^trait_ou \\| regimes \\| NA", "C12",
  "^species_traits \\| tree \\| repeated tip labels", "C12",
  "^rigid_permutations \\| biogeography \\| all zero", "C13",
  "^mc_data \\| \\[ \\| subset by names not present", "C13",
  "^env_over_time \\| env \\| a matrix", "C13",
  "^spatial_folds \\| coords \\| all sites at one place", "C13",
  "^rigid_permutations \\| coords \\| rows shuffled", "C2",
  "^(temporal_null|persistence) \\| x \\| steps out of order", "C7",
  # false alarms: population_shifts() splits each population in two random halves (help), so
  # the rows decide which individual falls in which half; the order of `tree$edge` is the
  # documented order of rates and regimes per edge; the env_*() functions give matrices
  # without site names; labels and numbers of trophic levels give statistics with other names
  # the sites of landscape_matrix() are the rows of `dispersal`, so its rows give their order
  "^landscape_matrix \\| dispersal \\| rows and columns named in different", "FA",
  "^population_shifts \\| individuals \\| rows shuffled", "FA",
  "^damocles_(loglik|fit) \\| (gamma|regimes) \\| .*(not the tree's|same tree reordered)", "FA",
  "^env_(over_time|seasonal|pulse) \\| env \\| names of the sites kept", "FA",
  "^env_surrogates \\| env \\| names kept in the result \\(parametric\\)", "FA",
  "^trophic_stats \\| levels \\| numbers or labels", "FA"),
  ncol = 2, byrow = TRUE, dimnames = list(NULL, c("pattern", "code")))

res <- do.call(rbind, results)
key <- paste(res$fun, res$arg, res$case, sep = " | ")
for (k in seq_len(nrow(known))) {
  hit <- grepl(known[k, "pattern"], key) & res$expected == "ok"
  res$expected[hit] <- known[k, "code"]
}
bad <- res$verdict %in% c("DIFFERS", "differs, warned", "INTERNAL", "WRONG", "SCRIPT")
res$expected[!bad & !res$expected %in% c("ok", "FA")] <- "ok"  # a rule only names bad verdicts

cat("\n", stamp(), " ", nrow(res), " cases in ", length(unique(res$fun)), " functions\n\n",
    sep = "")
cat("verdicts by lane:\n")
print(table(lane = res$lane, verdict = res$verdict))
cat("\nbad verdicts by code of the report (ok = not known before this run):\n")
print(table(code = res$expected[bad], verdict = res$verdict[bad]))
cat("\ncases with a bad verdict:\n")
shown <- res[bad, ]
shown <- shown[order(shown$expected, shown$fun), ]
cat(sprintf("%-4s %-8s %s\n     %s\n", shown$expected, shown$verdict,
            paste(shown$fun, shown$arg, shown$case, sep = " | "), shown$detail), sep = "")
new <- bad & res$expected == "ok"
cat("\n", if (any(new)) paste("🔴", sum(new), "bad verdicts not in the table of known ones") else
  "🟢 no bad verdict outside the table of known ones", "\n", sep = "")
cat("\ncases per function (lane 3, lane 5):\n")
counts <- table(res$fun, res$lane)
cat(paste0(rownames(counts), " (", counts[, 1], ", ", counts[, 2], ")"), fill = 98, sep = "; ")
saveRDS(list(date = stamp(), version = as.character(utils::packageVersion("comdynamite")),
             results = res, known = known), "data-raw/bughunt_inputs.rds")
cat(stamp(), "written data-raw/bughunt_inputs.rds\n")

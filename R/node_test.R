#' Node contrasts of a phylogeny
#'
#' Codes each node of a tree as a contrast between its two descendant clades, as
#' in Leibold et al. (2010). One clade starts at -1 and the other at 1, and the
#' value is halved at each node on the way to the tips. Species outside the node
#' get zero.
#'
#' With `branch_lengths = TRUE`, values follow section III of the supplement of Leibold
#' et al. (2010): each branch between a species and the node counts its length divided by
#' the number of species below it, and the sum is divided by the total length of that side
#' of the node. Species that share history get less weight, and each side still sums
#' to 1. The supplement proposes this coding for trees in which all species are equally
#' distant from the root.
#'
#' @param tree A `phylo` object with dichotomous nodes.
#' @param cherries `TRUE` or `FALSE`. Keep nodes that join two tips? The article tests them
#'   (its Figure 3), but the function `CreateNodeContrasts` of the authors leaves them out.
#' @param branch_lengths `TRUE` or `FALSE`. Use the branch lengths of `tree`?
#' @return Matrix with one row per tip and one column per node, named by the node
#'   numbers of `tree`.
#' @note Translated from the MATLAB function `CreateNodeContrasts` in the supplement of
#'   Leibold et al. (2010), with credit to its authors.
#' @references
#' Leibold, M. A., Economo, E. P., & Peres-Neto, P. (2010). Metacommunity
#' phylogenetics: separating the roles of environmental filters and historical
#' biogeography. *Ecology Letters*, 13, 1290--1299.
#' \doi{10.1111/j.1461-0248.2010.01523.x}
#' @family clades and biogeography
#' @examples
#' node_contrasts(ape::read.tree(text = "((a,b),(c,(d,e)));"))
#'
#' # Figure S2 of the supplement
#' tree <- ape::read.tree(text = "((((A:0.2,B:0.2):0.65,C:0.85):0.15,D:1):0.4,(E:0.5,F:0.5):0.9);")
#' round(node_contrasts(tree, branch_lengths = TRUE), 3)
#' @export
node_contrasts <- function(tree, cherries = TRUE, branch_lengths = FALSE) {
  cite_method("node_contrasts")
  check_tree(tree, branch_lengths = FALSE)
  check_flag(cherries, "cherries")
  check_flag(branch_lengths, "branch_lengths")
  if (branch_lengths && is.null(tree$edge.length)) {
    stop("`tree` has no branch lengths", call. = FALSE)
  }
  n_tips <- length(tree$tip.label)
  children <- split(tree$edge[, 2], tree$edge[, 1])
  if (any(lengths(children) != 2)) stop("the tree must be dichotomous and rooted", call. = FALSE)
  edge_length <- numeric(max(tree$edge))
  if (branch_lengths) edge_length[tree$edge[, 2]] <- tree$edge.length
  side_values <- contrast_sides(children, n_tips, edge_length, branch_lengths)
  informative <- Filter(function(node) cherries || any(children[[node]] > n_tips), names(children))
  contrasts <- vapply(informative, function(node) {
    pair <- children[[node]]
    out <- numeric(n_tips)
    for (side in 1:2) {
      values <- side_values(pair[side], c(-1, 1)[side])
      out[as.integer(sub(".*\\.", "", names(values)))] <- values
    }
    out
  }, numeric(n_tips))
  matrix(contrasts, n_tips, dimnames = list(tree$tip.label, informative))
}

#' the function that gives the values of the tips on one side of a node, from the node at the
#' top of that side and its sign: halved at each node, or weighted by the branch lengths
#' @noRd
contrast_sides <- function(children, n_tips, edge_length, branch_lengths) {
  # value of each tip below a node, starting from the value of the node
  spread <- function(node, value) {
    if (node <= n_tips) return(stats::setNames(value, node))
    unlist(lapply(children[[as.character(node)]], spread, value = value / 2),
           use.names = TRUE)
  }
  n_below <- function(node) {
    if (node <= n_tips) return(1)
    sum(vapply(children[[as.character(node)]], n_below, numeric(1)))
  }
  # branch lengths on the way to each tip, shared among the species below each branch
  shared <- function(node, value) {
    value <- value + edge_length[node] / n_below(node)
    if (node <= n_tips) return(stats::setNames(value, node))
    unlist(lapply(children[[as.character(node)]], shared, value = value), use.names = TRUE)
  }
  function(node, sign) {
    if (!branch_lengths) return(spread(node, sign))
    values <- shared(node, 0)
    # a clade with branches of length zero has equal weights
    if (sum(values) == 0) values[] <- 1
    sign * values / sum(values)
  }
}

#' Test clades against the environment, node by node
#'
#' Implements the regression of Leibold et al. (2010). For each node, sites without
#' species of that node are removed, the contrast is standardised with species
#' weights and summed within sites, and the result is regressed on the predictors
#' standardised with site weights, using the total of each site as weights, which is its
#' richness with incidence data. Each node shows
#' whether the two clades that split there differ in their response to the predictors.
#'
#' The test statistic is the explained over the residual sum of squares. It is
#' tested by permuting sites, and by replacing the species of the node with a random
#' set of the same size from all species. Following Peres-Neto et al. (2012) and ter Braak
#' et al. (2012), the p-value to report is the larger of the two tests. With many nodes these p-values need a correction, and
#' `p_adjusted` gives the false discovery rate that the article uses. This correction
#' needs many permutations, as the smallest p-value is 1 / (`n_perm` + 1). The article used
#' 9999, which is advisable with many nodes.
#'
#' The article permutes sites and species at once, which is `p_joint`. This tests the
#' null hypothesis that neither the environment nor the phylogeny matters, so it is not
#' a test of their association. In simulations where the environment acts but species
#' responses have no phylogenetic signal, `p_joint` rejected 76% of the nodes at the 5%
#' level, and `p_max` 4.8%.
#'
#' With few species at a node, permutations of species have little power, so `p_max` is
#' conservative: with the [daphniids] of the article, of 13 species, no predictor passes
#' it, whereas sites alone recover most of the environmental results of its Figure 3 (see
#' the article on validation).
#'
#' Each predictor gets a semipartial correlation, the square root of the loss of R2
#' when it is removed, with the sign of its slope when it is alone in the model. Like R2, it
#' uses the site weights of the fit.
#'
#' Biogeographic events follow the article: a column of `biogeography` has 1 for sites
#' in one area, -1 for sites in the other and 0 for sites in neither. Each event is
#' tested only in its sites, controlling for `env`. Other contrasts are allowed, for
#' example a column without zeros, which compares one area with all the others. Events
#' with few sites in one area give unstable values. [biogeography_matrix()] builds the
#' matrix from the area of each site.
#'
#' Free permutations treat sites as exchangeable. When sites of an area are neighbours and
#' the community has spatial structure of its own, they reject too often: 45% of tests at
#' the 5% level in a simulation with areas placed at random, against 5% with
#' [torus_permutations()] (see the article on analysing clades). `site_permutations` accepts
#' a restricted null model. For events, each row moves the areas across the sites, which
#' keep their community and predictors. In a landscape with edges, [rigid_permutations()]
#' and [patch_permutations()] give the permutations of each event for `area_permutations`.
#'
#' `r2_original`, `r2_adjusted_original` and the statistic equal the R2, adjusted R2 and
#' statistic of the MATLAB function `MetacommunityPhylogenetics` of the authors, checked in
#' Octave. Five parts of that function differ from this one:
#' \itemize{
#'   \item In the original, the species permutations shuffle only the first columns
#'     of the community matrix, as many as there are species in the node, so they
#'     do not draw from all species. Here they do.
#'   \item The original keeps the total of the observed data after permuting
#'     species. Here it is recalculated.
#'   \item The semipartial values of the original use the raw predictors, without an
#'     intercept, and multiply by the absolute slope. The article uses standardised
#'     predictors and divides by it, to keep only the sign, which is what we do.
#'   \item The original compares the permuted statistics as they are. The one of each
#'     predictor divides a proportion by a sum of squares, so it depends on the scale of the
#'     response, and with one predictor it does not rank draws as the global one does. Neither
#'     takes into account that draws of species occupy different numbers of sites. Here
#'     draws are ranked on F statistics. `statistic` is still the one of the original, and
#'     p-values of sites alone are the same, but those that use species differ.
#'   \item The R2 of the original sums squares without site weights, although the fit uses
#'     them, so it is not the R2 of a weighted regression and can exceed 1. Here `r2` and the
#'     semipartial correlations sum squares with the site weights and stay between 0 and 1;
#'     the R2 of the original is kept as `r2_original`. Both adjusted R2 use the degrees of
#'     freedom of an unweighted model. `statistic` and the F statistics on which draws are
#'     ranked keep the sums of squares of the original, so p-values do not depend on this
#'     choice.
#' }
#'
#' Nodes for which a predictor has no variance among the remaining sites, with too
#' few sites, or with a clade without individuals get `NA`. The original stops with an
#' error.
#'
#' Sites are matched by name when `comm`, `env` and `biogeography` all have row names, and
#' otherwise by position.
#'
#' @param comm Matrix with one row per site and one column per species. Species are
#'   matched to the rows of `nodes` by name, in any order, and those in only one of the
#'   two are dropped with a warning.
#'   Or an [mc_data()] object, whose parts fill the arguments left out (its tree gives `nodes`).
#' @param nodes Matrix of contrasts with one row per species, from
#'   [node_contrasts()].
#' @param env Predictor, or matrix or data frame of predictors, with one row per site.
#'   Columns must be numeric or logical: factors and character columns stop with an error, so
#'   code a factor as dummy variables first, for example with [stats::model.matrix()].
#' @param biogeography Optional matrix of biogeographic events with one row per site
#'   and values of 1, -1 and 0.
#' @param n_perm Number of permutations of sites, of species and of both. With
#'   `site_permutations`, only of species. One whole number, 1 or more.
#' @param site_permutations Optional matrix of site indices with one permutation per row,
#'   for example from [torus_permutations()], to use instead of free permutations of sites.
#' @param area_permutations Optional list with one matrix per event, from
#'   [rigid_permutations()] or [patch_permutations()], to use for the events instead of `site_permutations` or free
#'   permutations. Sites must be in the order of `comm`.
#' @param null Null model of sites: `"permutation"` (free, or `site_permutations` when given),
#'   or surrogates of the predictors with the same spatial autocorrelation, `"variogram"` or
#'   `"parametric"`, for landscapes with edges, or a list of surrogates from
#'   [env_surrogates()], with one row per site (or per occupied site), for example drawn
#'   within strata (see [env_surrogates()]; their rates of type I
#'   error were checked in [pcps_test()], not here). Surrogates need `coords`. They
#'   replace the permutations of sites, not those of the areas of `biogeography`.
#' @param coords Matrix of coordinates with one row per site, without missing or infinite
#'   values, for `null = "variogram"` or `"parametric"`. Taken from an [mc_data()] object when
#'   it has them.
#' @param cores One whole number, 1 or more: the number of cores, with nodes run in
#'   parallel. Not available on Windows, where one core is used. For reproducible p-values
#'   with more than one core, call `RNGkind("L'Ecuyer-CMRG")` before `set.seed()`. Results
#'   still depend on the number of cores.
#' @return List of class `mc_node_test` with `nodes`, a data frame with one row per
#'   node with `node`, `n_species`, `n_sites`, `r2`, `r2_adjusted`, `r2_original`,
#'   `r2_adjusted_original` (the R2 of the original code, see Details), `r2_weighted` (equal
#'   to `r2`, kept for compatibility until version 1.0.0), `statistic`,
#'   `p_site`, `p_species`, `p_max`, `p_joint`, `n_draws`, the valid draws of sites, since a
#'   draw without variance does not count, and `p_adjusted`; `semipartial`, a matrix of
#'   nodes by predictors; `p_partial_max`, with the larger of the two p-values for each of
#'   them; `p_partial_site`, with the p-values of sites alone; `p_partial_joint`, with
#'   those of the permutation of the article; `biogeography`, a list with the same
#'   four matrices for the events, or `NULL`; and `permutations`, the numbers of
#'   permutations, per event for `area_permutations`, and whether those of sites were free or
#'   restricted.
#' @note Translated from the MATLAB function `MetacommunityPhylogenetics` in the supplement of
#'   Leibold et al. (2010), with credit to its authors and with the differences listed in
#'   Details.
#' @references
#' Leibold, M. A., Economo, E. P., & Peres-Neto, P. (2010). Metacommunity
#' phylogenetics: separating the roles of environmental filters and historical
#' biogeography. *Ecology Letters*, 13, 1290--1299.
#' \doi{10.1111/j.1461-0248.2010.01523.x}
#'
#' Peres-Neto, P. R., Leibold, M. A., & Dray, S. (2012). Assessing the effects of
#' spatial contingency and environmental filtering on metacommunity phylogenetics.
#' *Ecology*, 93, S14--S30. \doi{10.1890/11-0494.1}
#'
#' ter Braak, C. J. F., Cormont, A., & Dray, S. (2012). Improved testing of species
#' traits-environment relationships in the fourth-corner problem. *Ecology*, 93,
#' 1525--1526.
#' @seealso [biogeography_matrix()] codes the events and [patch_permutations()] moves them in
#'   a landscape with edges. [plot_node_test()] and
#'   [plot_node_heatmap()] show the results. [pcc_test()] and
#'   [phylo_beta_test()] test the whole tree at once.
#' @family clades and biogeography
#' @examples
#' # daphniids of Leibold et al. (2010)
#' nodes <- node_contrasts(daphniids$tree_leibold)
#' set.seed(1)
#' out <- node_test(daphniids$comm, nodes, daphniids$env, n_perm = 49)
#' out
#' round(out$semipartial, 2)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_node_test(out, daphniids$tree_leibold, test = "site")
#' }
#' @export
node_test <- function(comm, nodes, env, biogeography = NULL, n_perm = 999, cores = 1,
                      site_permutations = NULL, area_permutations = NULL,
                      null = c("permutation", "variogram", "parametric"), coords = NULL) {
  cite_method("node_test")
  null <- check_null(null, site_permutations)
  if (inherits(comm, "mc_data")) {
    if (missing(nodes)) nodes <- node_contrasts(data_part(comm, "tree", "nodes"))
    if (missing(env)) env <- data_part(comm, "env")
    if (is.null(coords)) coords <- comm$coords
    comm <- comm$comm
  }
  check_count(n_perm, "n_perm")
  check_count(cores, "cores")
  if (!is.null(coords)) check_coords(coords)
  data <- node_test_data(comm, nodes, env, biogeography, site_permutations, area_permutations)
  comm <- data$comm
  nodes <- data$nodes
  env <- data$env
  node_names <- colnames(nodes) %||% seq_len(ncol(nodes))
  env_names <- colnames(env) %||% paste0("predictor", seq_len(ncol(env)))
  # forking is not available on Windows
  workers <- if (.Platform$OS.type == "windows") 1L else cores
  # with surrogates, the predictors move instead, the same draw for each node
  surrogates <- if (!identical(null, "permutation")) {
    site_null(null, list(occupied = rep(TRUE, nrow(comm))), env, env, coords, n_perm)
  }
  shuffle_sites <- site_shuffle(comm, env, surrogates, site_permutations)
  n_site <- if (!is.null(surrogates)) surrogates$n else if (is.null(site_permutations)) n_perm else
    nrow(site_permutations)
  results <- map_nodes(nodes, function(contrast) {
    one_node(comm, contrast, env, n_perm, shuffle_sites, n_site)
  }, "Nodes", workers)
  matrix_of <- function(field) node_matrix(results, field, node_names, env_names)
  structure(list(nodes = node_table(results, node_names), semipartial = matrix_of("semipartial"),
                 p_partial_max = matrix_of("p_partial_max"),
                 p_partial_site = matrix_of("p_partial_site"),
                 p_partial_joint = matrix_of("p_partial_joint"),
                 biogeography = if (!is.null(data$biogeography)) {
                   node_test_events(data, n_perm, site_permutations, area_permutations, workers)
                 },
                 permutations = permutation_record(n_perm, site_permutations,
                                                   area_permutations, null = null)),
            class = "mc_node_test")
}

#' the data of `node_test()` after its checks, with species in the order of `comm` and sites in
#' that of `comm`: a list with `comm`, `nodes`, `env` and `biogeography`
#' @noRd
node_test_data <- function(comm, nodes, env, biogeography, site_permutations,
                           area_permutations) {
  if (inherits(nodes, "phylo")) {
    stop("`nodes` is a tree: use `node_contrasts()` on it first", call. = FALSE)
  }
  comm <- check_comm(comm)
  nodes <- as.matrix(nodes)
  if (!is.numeric(nodes) || !all(is.finite(nodes))) {
    stop("`nodes` must be a numeric matrix without missing or infinite values, as from ",
         "`node_contrasts()`", call. = FALSE)
  }
  env <- check_env(env, comm)
  check_permutations(site_permutations, comm)
  if (!is.null(biogeography)) biogeography <- check_biogeography(biogeography, comm)
  check_area_permutations(area_permutations, biogeography, comm)
  species <- match_species(comm, rownames(nodes), "`nodes`")
  list(comm = comm[, species, drop = FALSE], nodes = nodes[species, , drop = FALSE], env = env,
       biogeography = biogeography)
}

#' runs `run` on each column of `nodes`, in batches of one node per worker, so that the progress
#' bar can follow them; a list with one result per node
#' @noRd
map_nodes <- function(nodes, run, name, workers) {
  columns <- seq_len(ncol(nodes))
  batches <- unname(split(columns, (columns - 1) %/% workers))
  results <- progress_map(batches, function(batch) {
    # moves the parent generator on, so each batch gets its own streams
    if (workers > 1) stats::runif(1)
    parallel::mclapply(batch, function(i) run(nodes[, i]), mc.cores = workers)
  }, name, parallel = FALSE)
  results <- unlist(results, recursive = FALSE)
  failed <- vapply(results, inherits, logical(1), "try-error")
  if (any(failed)) {
    stop("a node failed in a parallel worker: ", conditionMessage(attr(results[[which(failed)[1]]],
                                                                       "condition")), call. = FALSE)
  }
  results
}

#' the table of `node_test()` with one row per node, with a warning for nodes fitted exactly
#' @noRd
node_table <- function(results, node_names) {
  table <- data.frame(node = node_names, do.call(rbind, lapply(results, `[[`, "summary")))
  table$p_adjusted <- stats::p.adjust(table$p_max, "BH")
  # explained over explained plus residual sum of squares of the weighted fit
  fitted_share <- ifelse(is.infinite(table$statistic), 1,
                         table$statistic / (1 + table$statistic))
  warn_perfect_fit(fitted_share, paste("node", table$node),
                   "the predictors and the composition of")
  table
}

#' one field of the results of the nodes as a matrix with one row per node
#' @noRd
node_matrix <- function(results, field, node_names, names) {
  matrix(unlist(lapply(results, `[[`, field)), length(results), byrow = TRUE,
         dimnames = list(node_names, names))
}

#' the function that gives draw `r` of the null model of sites: the rows of the community are
#' permuted, freely or as in `site_permutations`, or the predictors take a surrogate
#' @noRd
site_shuffle <- function(comm, env, surrogates, site_permutations) {
  function(r) {
    if (!is.null(surrogates)) return(list(comm = comm, env = surrogates$env_at(r)))
    rows <- if (is.null(site_permutations)) sample.int(nrow(comm)) else site_permutations[r, ]
    list(comm = comm[rows, , drop = FALSE], env = env)
  }
}

#' the function that gives draw `r` of a restricted null model of an event: its areas move
#' across the sites, which keep their community and predictors
#' @noRd
area_shuffle <- function(comm, env, event, permutations) {
  function(r) {
    moved <- event[permutations[r, ]]
    sites <- moved != 0
    list(comm = comm[sites, , drop = FALSE],
         env = cbind(moved[sites], env[sites, , drop = FALSE]))
  }
}

#' the tests of the biogeographic events of `node_test()`, each in its sites and controlling for
#' the predictors; `data` comes from `node_test_data()`. A list of four matrices of nodes by
#' events
#' @noRd
node_test_events <- function(data, n_perm, site_permutations, area_permutations, workers) {
  biogeography <- data$biogeography
  nodes <- data$nodes
  events <- colnames(biogeography) %||% paste0("event", seq_len(ncol(biogeography)))
  by_event <- lapply(seq_len(ncol(biogeography)), function(e) {
    sites <- biogeography[, e] != 0
    predictors <- cbind(biogeography[sites, e], data$env[sites, , drop = FALSE])
    local_comm <- data$comm[sites, , drop = FALSE]
    permutations <- area_permutations[[e]] %||% site_permutations
    shuffle <- if (is.null(permutations)) {
      function(r) {
        list(comm = local_comm[sample.int(nrow(local_comm)), , drop = FALSE],
             env = predictors)
      }
    } else {
      area_shuffle(data$comm, data$env, biogeography[, e], permutations)
    }
    n_area <- if (is.null(permutations)) n_perm else nrow(permutations)
    map_nodes(nodes, function(contrast) {
      one_node(local_comm, contrast, predictors, n_perm, shuffle, n_area)
    }, paste("Nodes,", events[e]), workers)
  })
  first <- function(field) {
    vapply(by_event, function(event) {
      vapply(event, function(node) node[[field]][1], numeric(1))
    }, numeric(ncol(nodes)))
  }
  node_names <- colnames(nodes) %||% seq_len(ncol(nodes))
  shaped <- function(x) {
    matrix(x, ncol(nodes), length(events), dimnames = list(node_names, events))
  }
  list(semipartial = shaped(first("semipartial")),
       p_partial_max = shaped(first("p_partial_max")),
       p_partial_site = shaped(first("p_partial_site")),
       p_partial_joint = shaped(first("p_partial_joint")))
}

#' Matrix of biogeographic events
#'
#' Codes the events of [node_test()] from the area of each site, for example the refugium,
#' basin or island where it lies. Each event gets 1 for sites on one side, -1 for sites on
#' the other and 0 for sites on neither.
#'
#' Events should come from a hypothesis stated in advance. Leibold et al. (2010) contrasted
#' areas on the two sides of historical barriers, and Leibold & Chase (2018, chapter 9) a
#' published biogeographic hypothesis. A named list in `contrast` gives this design, and
#' nested events are written as nested groups of areas. `contrast = "others"` compares each
#' area with the rest, which does not need that hypothesis, but asks a different question
#' and is better seen as exploratory.
#'
#' A site on both sides of an event gets 0.
#'
#' The sites of an area are often neighbours, so their number overstates the information
#' in an event. See `site_permutations` in [node_test()] and [patch_permutations()].
#'
#' @param area Area of each site, with `NA` for sites outside all areas, or a matrix or data
#'   frame with one row per site and one column per area, with 1 or `TRUE` for the sites of
#'   each area. Polygons can give it with `sf::st_join()` or `sf::st_intersects()`.
#' @param contrast Named list of events, each a list with the areas of the two sides, or
#'   `"others"` for one event per area.
#' @param outside For `contrast = "others"`, sites outside all areas are left out of each
#'   event with `"zero"` or count as the other side with `"other"`.
#' @param min_sites One whole number, 0 or more. A warning is given for events with fewer sites
#'   on one side. This is a
#'   rule of thumb, not a value from the literature.
#' @return Matrix with one row per site and one column per event, with values of 1, -1 and 0.
#' @references
#' Leibold, M. A., & Chase, J. M. (2018). *Metacommunity Ecology*. Monographs in Population
#' Biology 59. Princeton University Press. \doi{10.2307/j.ctt1wf4d24}
#'
#' Leibold, M. A., Economo, E. P., & Peres-Neto, P. (2010). Metacommunity
#' phylogenetics: separating the roles of environmental filters and historical
#' biogeography. *Ecology Letters*, 13, 1290--1299.
#' \doi{10.1111/j.1461-0248.2010.01523.x}
#' @family clades and biogeography
#' @examples
#' area <- rep(c("north", "centre", "south", NA), c(8, 6, 6, 10))
#'
#' # a barrier between the north and the rest, and a later one between centre and south
#' events <- list(barrier = list("north", c("centre", "south")),
#'                river = list("centre", "south"))
#' colSums(biogeography_matrix(area, events) == 1)
#'
#' # each area against the others
#' head(biogeography_matrix(area, "others"))
#' @export
biogeography_matrix <- function(area, contrast = "others", outside = c("zero", "other"),
                                min_sites = 5) {
  outside <- match.arg(outside)
  check_count(min_sites, "min_sites", min = 0)
  member <- area_membership(area)
  inside <- if (outside == "zero") rowSums(member) > 0 else rep(TRUE, nrow(member))
  sides <- function(first, second) {
    in_any <- function(areas) rowSums(member[, areas, drop = FALSE]) > 0
    in_any(first) * 1 - in_any(second) * 1
  }
  events <- if (identical(contrast, "others")) {
    away <- ifelse(inside, -1, 0)
    vapply(colnames(member), function(a) ifelse(member[, a], 1, away), numeric(nrow(member)))
  } else {
    check_events(contrast, colnames(member))
    vapply(contrast, function(event) sides(event[[1]], event[[2]]), numeric(nrow(member)))
  }
  events <- matrix(events, nrow(member), dimnames = list(rownames(member), colnames(events)))
  smaller <- pmin(colSums(events == 1), colSums(events == -1))
  if (any(smaller < min_sites)) {
    warning("fewer than ", min_sites, " sites on one side of: ",
            toString(names(smaller)[smaller < min_sites]), call. = FALSE)
  }
  events
}

#' one logical column per area
#' @noRd
area_membership <- function(area) {
  if (is.matrix(area) || is.data.frame(area)) {
    member <- as.matrix(area)
    if (is.null(colnames(member)) || !all(member %in% c(0, 1))) {
      stop("`area` as a matrix needs names of areas and values of 0 and 1", call. = FALSE)
    }
    return(member == 1)
  }
  areas <- sort(unique(as.character(area)))
  if (length(areas) < 2) stop("`area` needs at least two areas", call. = FALSE)
  member <- outer(as.character(area), areas, `==`)
  member[is.na(member)] <- FALSE
  dimnames(member) <- list(names(area), areas)
  member
}

check_events <- function(contrast, areas) {
  well_formed <- is.list(contrast) && !is.null(names(contrast)) &&
    all(lengths(contrast) == 2)
  if (!well_formed) {
    stop("`contrast` must be \"others\" or a named list of events, each with two sides, as ",
         "`list(barrier = list(\"north\", c(\"centre\", \"south\")))`", call. = FALSE)
  }
  unknown <- setdiff(unlist(contrast), areas)
  if (length(unknown) > 0) {
    stop("areas in `contrast` not found in `area`: ", toString(unknown),
         call. = FALSE)
  }
}

#' events with one row per site, in the order of `comm`
#' @noRd
check_biogeography <- function(biogeography, comm) {
  biogeography <- check_sites(as.matrix(biogeography), comm, "`biogeography`")
  if (!all(biogeography %in% c(-1, 0, 1))) {
    stop("`biogeography` needs values of 1, -1 and 0. `biogeography_matrix()` builds it from ",
         "the area of each site", call. = FALSE)
  }
  biogeography
}

#' stops unless `area_permutations` has one matrix of permutations of the sites per event
#' @noRd
check_area_permutations <- function(permutations, biogeography, comm) {
  if (is.null(permutations)) return(invisible())
  if (is.null(biogeography)) {
    stop("`area_permutations` needs `biogeography`", call. = FALSE)
  }
  if (!is.list(permutations) || length(permutations) != ncol(biogeography)) {
    stop("`area_permutations` needs one matrix per event, as given by `rigid_permutations()` ",
         "or `patch_permutations()`", call. = FALSE)
  }
  for (event in permutations) {
    check_permutations(event, comm, "`area_permutations`")
    check_area_order(event, comm)
  }
}

#' stops when the permutations of an event name the sites in another order than `comm`
#' @noRd
check_area_order <- function(event, comm) {
  if (!is.null(colnames(event)) && !is.null(rownames(comm)) &&
        !identical(colnames(event), rownames(comm))) {
    stop("sites of `area_permutations` are not in the order of `comm`", call. = FALSE)
  }
}

#' @export
print.mc_node_test <- function(x, ...) {
  tested <- x$nodes[!is.na(x$nodes$p_max), ]
  cat("<mc_node_test>", nrow(x$nodes), "nodes,", nrow(tested), "tested\n")
  permutation_line(x$permutations)
  cat("nodes with p (max) <= 0.05:", sum(tested$p_max <= 0.05), "before correction,",
      sum(tested$p_adjusted <= 0.05), "after\n")
  untested <- nrow(x$nodes) - nrow(tested)
  if (untested > 0) {
    cat("nodes not tested:", untested, "(a clade without individuals, too few sites or a",
        "predictor without variance in the sites of the node)\n")
  }
  invisible(x)
}

#' the result of `one_node()` for a node whose model cannot be fitted: all NA but the numbers
#' of species and sites
#' @noRd
untested_node <- function(n_species, n_sites, n_env) {
  blank <- rep(NA_real_, n_env)
  list(summary = data.frame(n_species = n_species, n_sites = n_sites,
                            r2 = NA_real_, r2_adjusted = NA_real_,
                            r2_original = NA_real_,
                            r2_adjusted_original = NA_real_,
                            r2_weighted = NA_real_, statistic = NA_real_,
                            p_site = NA_real_, p_species = NA_real_, p_max = NA_real_,
                            p_joint = NA_real_, n_draws = NA_integer_),
       semipartial = blank, p_partial_max = blank, p_partial_site = blank,
       p_partial_joint = blank)
}

#' the test of one node: the fit of its contrast, the three null models and their p-values; a
#' list with `summary`, a data frame of one row, and the values of each predictor
#' @noRd
one_node <- function(comm, contrast, env, n_perm, shuffle, n_site) {
  members <- which(contrast != 0)
  values <- contrast[members]
  observed <- node_fit(comm[, members, drop = FALSE], values, env)
  if (is.na(observed$statistic)) {
    return(untested_node(length(members), observed$n_sites, ncol(env)))
  }
  null_of <- function(n, draw) {
    t(vapply(seq_len(n), function(r) {
      fit <- draw(r)
      c(fit$f, fit$partial_f)
    }, numeric(ncol(env) + 1)))
  }
  by_site <- null_of(n_site, function(r) {
    moved <- shuffle(r)
    node_fit(moved$comm[, members, drop = FALSE], values, moved$env)
  })
  by_taxa <- null_of(n_perm, function(r) {
    node_fit(comm[, sample.int(ncol(comm), length(members)), drop = FALSE], values, env)
  })
  by_both <- null_of(n_site, function(r) {
    moved <- shuffle(r)
    node_fit(moved$comm[, sample.int(ncol(comm), length(members)), drop = FALSE], values,
             moved$env)
  })
  p_site <- permutation_p(by_site[, 1], observed$f)
  p_species <- permutation_p(by_taxa[, 1], observed$f)
  p_joint <- permutation_p(by_both[, 1], observed$f)
  partial_p <- function(null) {
    vapply(seq_len(ncol(env)), function(j) permutation_p(null[, j + 1], observed$partial_f[j]),
           numeric(1))
  }
  partial_site <- partial_p(by_site)
  partial_taxa <- partial_p(by_taxa)
  partial_joint <- partial_p(by_both)
  list(summary = data.frame(n_species = length(members), n_sites = observed$n_sites,
                            r2 = observed$r2, r2_adjusted = observed$r2_adjusted,
                            r2_original = observed$r2_original,
                            r2_adjusted_original = observed$r2_adjusted_original,
                            r2_weighted = observed$r2,
                            statistic = observed$statistic, p_site = p_site, p_species = p_species,
                            p_max = max(p_site, p_species), p_joint = p_joint,
                            n_draws = sum(!is.na(by_site[, 1]))),
       semipartial = observed$semipartial, p_partial_max = pmax(partial_site, partial_taxa),
       p_partial_site = partial_site, p_partial_joint = partial_joint)
}

#' statistics of one node; all NA when the model cannot be fitted. `statistic` is that of
#' the original code. Draws are ranked on F, which is free of the scale of the response and
#' takes into account that draws can occupy different numbers of sites
#' @noRd
node_fit <- function(incidence, values, env) {
  occupied <- rowSums(incidence) > 0
  incidence <- incidence[occupied, , drop = FALSE]
  env <- env[occupied, , drop = FALSE]
  n <- nrow(incidence)
  p <- ncol(env)
  failed <- list(statistic = NA_real_, f = NA_real_, partial_f = rep(NA_real_, p), n_sites = n)
  site_weights <- rowSums(incidence)
  species_weights <- colSums(incidence)
  both_clades <- any(species_weights[values > 0] > 0) && any(species_weights[values < 0] > 0)
  if (!both_clades || n < p + 2 || any(no_variance(env))) return(failed)
  standard <- weighted_standardise(matrix(values), species_weights)
  response <- drop(incidence %*% standard)
  predictors <- weighted_standardise(env, site_weights)
  fit <- weighted_fit(predictors, response, site_weights)
  if (is.null(fit)) return(failed)
  # sums of squares as in the original code, without site weights: they give `statistic`
  # and the F statistics on which draws are ranked
  total <- sum(response^2)
  explained <- sum(fit^2)
  residual <- sum((response - fit)^2)
  r2_original <- explained / total
  reduced <- lapply(seq_len(p), function(j) {
    if (p == 1) return(rep(0, n))
    weighted_fit(predictors[, -j, drop = FALSE], response, site_weights)
  })
  partial_original <- vapply(reduced, function(f) r2_original - sum(f^2) / total, numeric(1))
  # the same with site weights, as in the weighted fit: R2 between 0 and 1
  weighted_total <- sum(site_weights * response^2)
  r2 <- sum(site_weights * fit^2) / weighted_total
  partial_r2 <- vapply(reduced, function(f) r2 - sum(site_weights * f^2) / weighted_total,
                       numeric(1))
  slopes <- colSums(site_weights * predictors * response)
  mean_residual <- residual / (n - p - 1)
  adjust <- function(x) 1 - (n - 1) / (n - p - 1) * (1 - x)
  list(statistic = explained / residual, f = explained / p / mean_residual,
       partial_f = partial_original * total / mean_residual, r2 = r2,
       r2_adjusted = adjust(r2), r2_original = r2_original,
       r2_adjusted_original = adjust(r2_original),
       semipartial = sign(slopes) * sqrt(pmax(partial_r2, 0)), n_sites = n)
}

weighted_fit <- function(predictors, response, weights) {
  cross <- crossprod(predictors, weights * predictors)
  if (rcond(cross) < .Machine$double.eps) return(NULL)
  drop(predictors %*% solve(cross, crossprod(predictors, weights * response)))
}

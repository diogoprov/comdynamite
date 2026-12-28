# Checks shared by the analysis functions, with messages that say what to do.

#' numeric community without missing or negative values
#' @noRd
check_comm <- function(comm) {
  check_numeric_columns(comm, "`comm`", "Move names of sites to row names.")
  comm <- as.matrix(comm)
  if (!is.numeric(comm) && !is.logical(comm)) stop("`comm` is not numeric", call. = FALSE)
  comm <- comm * 1
  if (anyNA(comm)) stop("`comm` has missing values", call. = FALSE)
  if (any(is.infinite(comm))) stop("`comm` has infinite values", call. = FALSE)
  if (any(comm < 0)) stop("`comm` has negative values", call. = FALSE)
  comm
}

#' numeric predictors in the order of the sites of `comm`, each with variance and, when
#' `collinear` is FALSE, none a combination of the others
#' stops unless `tree` is a phylo object (with branch lengths, if asked); `name` is the argument
#' @noRd
check_tree <- function(tree, branch_lengths = TRUE, name = "`tree`") {
  if (!inherits(tree, "phylo")) {
    stop(name, " must be a `phylo` object, such as one from treeshapesim::sim_tree_shape()",
         call. = FALSE)
  }
  if (branch_lengths && is.null(tree$edge.length)) {
    stop(name, " needs branch lengths", call. = FALSE)
  }
  if (branch_lengths && (!is.numeric(tree$edge.length) || !all(is.finite(tree$edge.length)) ||
                           any(tree$edge.length < 0))) {
    stop(name, " has branch lengths that are missing, infinite or negative", call. = FALSE)
  }
  if (branch_lengths && length(tree$edge.length) > 1 && all(tree$edge.length == 0)) {
    stop("all the branches of ", name, " have length 0", call. = FALSE)
  }
  invisible(tree)
}

#' stops unless `x` is one finite whole number between `min` and `max`; NULL passes when
#' `null_ok` is TRUE
#' @noRd
check_count <- function(x, name, min = 1, max = Inf, null_ok = FALSE) {
  if (null_ok && is.null(x)) return(invisible(x))
  if (!is_whole_number(x) || x < min || x > max) {
    range <- if (is.finite(max)) paste0(" between ", min, " and ", max) else
      paste0(", ", min, " or more")
    stop("`", name, "` must be one whole number", range, call. = FALSE)
  }
  invisible(x)
}

#' TRUE when `x` is one finite whole number
#' @noRd
is_whole_number <- function(x) {
  is.numeric(x) && length(x) == 1 && is.finite(x) && x == round(x)
}

#' stops unless `x` is one number (not NA) between `lower` and `upper`, which are excluded when
#' `open` is TRUE (or a pair of logicals for each end); infinite values pass only when
#' `finite` is FALSE, and NULL only when `null_ok` is TRUE
#' @noRd
check_number <- function(x, name, lower = -Inf, upper = Inf, open = FALSE, finite = TRUE,
                         null_ok = FALSE) {
  if (null_ok && is.null(x)) return(invisible(x))
  open <- rep_len(open, 2)
  ok <- is_one_number(x, finite) && number_within(x, lower, upper, open)
  if (!ok) stop("`", name, "` must be ", number_range(lower, upper, open, finite),
                call. = FALSE)
  invisible(x)
}

#' TRUE when `x` is one number that is not NA and, when `finite` is TRUE, not infinite
#' @noRd
is_one_number <- function(x, finite) {
  is.numeric(x) && length(x) == 1 && !is.na(x) && (!finite || is.finite(x))
}

#' TRUE when the number `x` lies between `lower` and `upper`, excluded where `open` is TRUE
#' @noRd
number_within <- function(x, lower, upper, open) {
  (if (open[1]) x > lower else x >= lower) && (if (open[2]) x < upper else x <= upper)
}

#' the range of `check_number()` in words
#' @noRd
number_range <- function(lower, upper, open, finite) {
  kind <- if (finite) "one finite number" else "one number"
  low <- if (open[1]) "greater than " else ""
  high <- if (open[2]) "less than " else ""
  if (is.finite(lower) && is.finite(upper)) return(two_sided_range(kind, lower, upper, open))
  one_sided_range(kind, lower, upper, open, low, high)
}

#' the words of `number_range()` when at most one limit is finite; `low` and `high` are the
#' words that go before an excluded limit
#' @noRd
one_sided_range <- function(kind, lower, upper, open, low, high) {
  if (is.finite(lower)) return(paste0(kind, ", ", low, lower, if (open[1]) "" else " or more"))
  if (is.finite(upper)) return(paste0(kind, ", ", high, upper, if (open[2]) "" else " or less"))
  kind
}

#' the words of `number_range()` when both limits are finite
#' @noRd
two_sided_range <- function(kind, lower, upper, open) {
  if (!any(open)) return(paste0(kind, " between ", lower, " and ", upper))
  paste0(kind, " ", if (open[1]) "greater than " else "from ", lower, " and ",
         if (open[2]) "less than " else "up to ", upper)
}

#' stops unless `x` is one TRUE or FALSE
#' @noRd
check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("`", name, "` must be TRUE or FALSE", call. = FALSE)
  }
  invisible(x)
}

#' stops unless `x` is one character string (not NA); NULL passes when `null_ok` is TRUE
#' @noRd
check_string <- function(x, name, null_ok = FALSE) {
  if (null_ok && is.null(x)) return(invisible(x))
  if (!is.character(x) || length(x) != 1 || is.na(x)) {
    stop("`", name, "` must be one character string", call. = FALSE)
  }
  invisible(x)
}

#' TRUE for columns (or a vector) whose spread is zero up to rounding error, which `var(x) == 0`
#' misses when the values carry floating-point noise
#' @noRd
no_variance <- function(x) {
  x <- as.matrix(x)
  apply(x, 2, function(column) {
    scale <- max(1, abs(column), na.rm = TRUE)
    diff(range(column, na.rm = TRUE)) <= sqrt(.Machine$double.eps) * scale
  })
}

check_env <- function(env, comm, name = "`env`", collinear = FALSE) {
  if (is.null(env)) stop(name, " is NULL", call. = FALSE)
  check_numeric_columns(env, name, paste("Move names of sites to row names and code factors as",
                                         "dummy variables, for example with `model.matrix()`."))
  env <- as.matrix(env)
  if (!is.numeric(env) && !is.logical(env)) stop(name, " is not numeric", call. = FALSE)
  env <- check_sites(env * 1, comm, name)
  if (anyNA(env)) {
    stop(name, " has missing values in ", sum(!stats::complete.cases(env)), " sites. Remove them ",
         "from ", name, " and `comm`", call. = FALSE)
  }
  if (any(is.infinite(env))) stop(name, " has infinite values", call. = FALSE)
  labels <- colnames(env) %||% seq_len(ncol(env))
  constant <- no_variance(env)
  if (any(constant)) {
    stop("predictors without variance in ", name, ": ", toString(labels[constant]),
         call. = FALSE)
  }
  if (!collinear && qr(sweep(env, 2, colMeans(env)))$rank < ncol(env)) {
    stop("predictors are collinear in ", name, call. = FALSE)
  }
  env
}

#' one row per site, matched by name when both have names of sites
#' @noRd
check_sites <- function(x, comm, name) {
  if (nrow(x) != nrow(comm)) {
    stop(name, " has ", nrow(x), " rows and `comm` has ", nrow(comm), " sites", call. = FALSE)
  }
  sites <- rownames(comm)
  if (is.null(sites) || is.null(rownames(x))) return(x)
  check_unique_sites(sites, "`comm`")
  check_unique_sites(rownames(x), name)
  different <- union(setdiff(rownames(x), sites), setdiff(sites, rownames(x)))
  if (length(different) > 0) {
    stop("sites of ", name, " and `comm` have different names: ", species_list(different),
         call. = FALSE)
  }
  x[sites, , drop = FALSE]
}

#' the positions in `names` of the sites `reference`, so that `x[site_order(...)]` follows them:
#' by name when both have names; TRUE, the order given, otherwise. Names 1, 2, ... in order, which
#' as.matrix(dist()) gives when there are none, do not count when the others are different
#' @noRd
site_order <- function(names, reference, name, reference_name) {
  if (is.null(names) || is.null(reference)) return(TRUE)
  check_unique_sites(names, name)
  check_unique_sites(reference, reference_name)
  different <- union(setdiff(names, reference), setdiff(reference, names))
  if (length(different) == 0) return(match(reference, names))
  numbered <- function(x) identical(x, as.character(seq_along(x)))
  if (numbered(names) || numbered(reference)) return(TRUE)
  stop("sites of ", name, " and ", reference_name, " have different names: ",
       species_list(different), call. = FALSE)
}

#' the positions in `names` of `reference` when both have the same names in some order, and TRUE,
#' the order given, otherwise: for arguments whose names may be of another data set
#' @noRd
same_names_order <- function(names, reference) {
  if (is.null(names) || is.null(reference) || anyDuplicated(names) || anyDuplicated(reference) ||
        !setequal(names, reference)) {
    return(TRUE)
  }
  match(reference, names)
}

#' the square matrix `x` with rows and columns in the order of the sites `reference`
#' @noRd
square_by_site <- function(x, reference, name, reference_name) {
  rows <- site_order(rownames(x), reference, name, reference_name)
  cols <- site_order(colnames(x), reference, name, reference_name)
  x[rows, cols, drop = FALSE]
}

#' a vector `x` with one value per species or site, or a matrix with one row per species or
#' site, in the order of `reference`, the names of the species or sites. Names in another
#' order are followed; names that are not those of `reference` at all are labels of something
#' else, and the order given is kept; names that are only partly those of `reference` stop
#' @noRd
by_reference <- function(x, reference, name, what = "species") {
  rows <- length(dim(x)) >= 2
  given <- if (rows) rownames(x) else names(x)
  size <- if (rows) nrow(x) else length(x)
  if (is.null(given) || size == 1 || size != length(reference) ||
        identical(given, reference) || !any(given %in% reference)) {
    return(x)
  }
  if (anyDuplicated(given) || !setequal(given, reference)) {
    stop("the names of `", name, "` must be the ", what, ": ", toString(utils::head(reference, 5)),
         if (length(reference) > 5) ", ...", call. = FALSE)
  }
  order <- match(reference, given)
  if (!rows) return(x[order])
  if (length(dim(x)) == 3) x[order, , , drop = FALSE] else x[order, , drop = FALSE]
}

#' the environment through time (a matrix of sites x steps, a list of them or an array of
#' sites x steps x axes) with the sites in the order of `sites`
#' @noRd
env_time_by_site <- function(env_time, sites) {
  if (is.list(env_time) && !is.data.frame(env_time)) {
    return(lapply(env_time, by_reference, sites, "env_time", "sites"))
  }
  by_reference(env_time, sites, "env_time", "sites")
}

#' stops when the columns `columns` of `data`, which say the site and species of each row, have
#' missing values
#' @noRd
check_row_ids <- function(data, columns) {
  for (column in columns) {
    if (anyNA(data[[column]])) {
      stop("column `", column, "` has missing values: every row needs one", call. = FALSE)
    }
  }
  invisible(data)
}

#' stops when every population of a site has abundance 0, which leaves its weights undefined
#' @noRd
check_site_abundance <- function(abundance, site) {
  total <- tapply(abundance, site, sum)
  if (any(total == 0)) {
    stop("`abundance` is 0 for every population of site ", toString(names(total)[total == 0]),
         call. = FALSE)
  }
  invisible(NULL)
}

#' the coordinates, checked, with the sites in the order of `comm` when both have names. A
#' different number of rows is left to the function that uses them, which says what it needs
#' @noRd
match_coords <- function(coords, comm) {
  # as.matrix() drops the row names that a data frame gives when there are none
  coords <- as.matrix(check_coords(coords))
  if (is.data.frame(comm)) comm <- as.matrix(comm)
  if (!identical(nrow(coords), nrow(comm))) return(coords)
  check_sites(coords, comm, "`coords`")
}

#' rows with missing values: `na_action = "fail"` stops, "omit" reports how many rows are left
#' out; returns the logical vector of the rows to keep
#' @noRd
handle_missing <- function(values, na_action, name, unit = "individuals") {
  keep <- stats::complete.cases(values)
  n <- sum(!keep)
  if (n > 0) {
    if (na_action == "fail") {
      stop(n, " ", unit, " have missing values in ", name,
           "; remove them or set `na_action = \"omit\"`", call. = FALSE)
    }
    message(n, " ", unit, " with missing values in ", name, " left out")
  }
  keep
}

#' warns when fits leave no residual variation (R2 of 1 up to rounding error), where F
#' statistics, standard errors and p-values lose their meaning; `labels` names the fits
#' @noRd
warn_perfect_fit <- function(r2, labels, what) {
  exact <- !is.na(r2) & abs(1 - r2) < sqrt(.Machine$double.eps)
  if (any(exact)) {
    warning(what, " fit exactly, with no residual variation (R2 = 1 up to rounding error): ",
            toString(labels[exact]),
            ". Their F statistics, standard errors and p-values are not meaningful",
            call. = FALSE)
  }
  invisible(exact)
}

#' collinearity of the predictors of a linear model: stops when a column of the design matrix
#' (with intercept) is a linear combination of the others, and warns, without removing any
#' variable, when a variance inflation factor exceeds `vif_max`
#' @noRd
check_collinear <- function(design, name, vif_max = 10) {
  design <- as.matrix(design)
  decomposition <- qr(design)
  if (decomposition$rank < ncol(design)) {
    aliased <- colnames(design)[decomposition$pivot[-seq_len(decomposition$rank)]]
    stop("the predictors of ", name, " are collinear: ", toString(aliased),
         " is a linear combination of the others; remove it", call. = FALSE)
  }
  x <- design[, colnames(design) != "(Intercept)", drop = FALSE]
  if (ncol(x) < 2) return(invisible(NULL))
  vif <- diag(solve(stats::cor(x)))
  high <- vif > vif_max
  if (any(high)) {
    warning("the predictors of ", name, " are strongly correlated (variance inflation factor ",
            "above ", vif_max, ": ", paste0(names(vif)[high], " = ", signif(vif[high], 3),
                                            collapse = ", "),
            "); their effects are poorly separated. No variable was removed",
            call. = FALSE)
  }
  invisible(vif)
}

#' stops when site names are repeated, since sites are matched by name
#' @noRd
check_unique_sites <- function(sites, name) {
  repeated <- unique(sites[duplicated(sites)])
  if (length(repeated) > 0) {
    stop("site names of ", name, " are repeated: ", species_list(repeated),
         ". Give each site a distinct name.", call. = FALSE)
  }
  invisible(sites)
}

check_numeric_columns <- function(x, name, advice) {
  if (!is.data.frame(x)) return(invisible())
  bad <- names(x)[!vapply(x, function(column) is.numeric(column) || is.logical(column), logical(1))]
  if (length(bad) > 0) {
    stop("columns of ", name, " that are not numeric: ", toString(bad), ". ", advice,
         call. = FALSE)
  }
}

check_permutations <- function(permutations, comm, name = "`site_permutations`") {
  if (is.null(permutations)) return(invisible())
  n <- nrow(comm)
  if (!is.matrix(permutations) || ncol(permutations) != n) {
    stop(name, " needs one column per site (", n, ") and one row per permutation",
         call. = FALSE)
  }
  if (!all(apply(permutations, 1, function(row) all(sort(row) == seq_len(n))))) {
    stop("each row of ", name, " must hold each site once", call. = FALSE)
  }
}

#' a loop with a progress bar and an estimate of the time left, which appears only in
#' interactive sessions with purrr installed and when the loop takes more than a few seconds
#' @noRd
progress_map <- function(x, f, name, parallel = TRUE) {
  if (parallel && future_workers() > 1) {
    return(future.apply::future_lapply(x, f, future.seed = TRUE))
  }
  if (interactive() && requireNamespace("purrr", quietly = TRUE)) {
    return(purrr::map(x, f, .progress = name)) # nocov
  }
  lapply(x, f)
}

#' workers of the plan the user chose with future::plan(), 1 without one
#' @noRd
future_workers <- function(installed = requireNamespace("future.apply", quietly = TRUE)) {
  if (!installed) return(1)
  future::nbrOfWorkers()
}

#' what the null models used, kept in the results and shown when they are printed
#' @noRd
permutation_record <- function(n_perm, site_permutations = NULL, area_permutations = NULL,
                               null = "permutation") {
  restricted <- !is.null(site_permutations)
  given <- is.list(null)
  record <- list(species = n_perm, sites = if (given) length(null) else if (restricted)
                   nrow(site_permutations) else n_perm,
                 null = if (given) "surrogates" else if (null != "permutation") null else
                   if (restricted) "restricted" else
                   "free")
  if (!is.null(area_permutations)) record$areas <- vapply(area_permutations, nrow, 1L)
  record
}

permutation_line <- function(record) {
  sites <- if (record$null %in% c("variogram", "parametric", "surrogates")) {
    paste0(record$sites, " ", if (record$null != "surrogates") paste0(record$null, " "),
           "surrogates of the predictors")
  } else {
    paste0(record$sites, " ", record$null, " of sites")
  }
  cat("permutations: ", sites, ", ", record$species, " of species",
      if (!is.null(record$areas)) {
        paste0(", of areas ", paste(names(record$areas), record$areas, collapse = ", "))
      },
      "; smallest possible p: ",
      format(1 / (min(record$sites, record$species, record$areas) + 1), digits = 2), "\n",
      sep = "")
}

#' sites with individuals. With restricted permutations, empty sites stay in the landscape, so
#' draws take the predictors of any site and keep those that land on occupied sites. Row r of
#' the result gives the rows of the predictors for the occupied sites
#' @noRd
site_draws <- function(comm, n_perm, site_permutations) {
  occupied <- rowSums(comm) > 0
  if (is.null(site_permutations)) {
    return(list(occupied = occupied, rows = t(replicate(n_perm, sample.int(nrow(comm))))))
  }
  list(occupied = occupied, rows = site_permutations[, occupied, drop = FALSE])
}

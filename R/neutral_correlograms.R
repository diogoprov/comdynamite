#' Spatial autocorrelation test of neutral and niche patterns in species abundances
#'
#' Applies the protocol of Diniz-Filho et al. (2012), which adapts the test of Sokal &
#' Wartenberg (1983) for isolation by distance to species abundances. It asks whether the
#' spatial structure of abundances is what neutral dynamics with limited dispersal would
#' produce, or whether species share responses to a spatially structured factor.
#'
#' Under neutral dynamics with limited and similar dispersal, species abundances are
#' spatially structured, but each species drifts on its own. This gives three predictions:
#' (i) the abundances of different species are uncorrelated; (ii) their Moran's I
#' correlograms are similar, with positive autocorrelation at short distances; and
#' (iii) there is no relationship between the similarity of two correlograms and the
#' correlation between the two abundance surfaces. When some species respond to a common
#' environmental gradient, they become correlated with each other and their correlograms
#' become similar, so that pairs of species with similar correlograms (small Manhattan
#' distance) tend to be correlated, and the Mantel correlation between the two matrices
#' moves away from zero (negative, with the matrices compared here).
#'
#' The protocol has these steps:
#'
#' 1. A Moran's I correlogram for each species, with `n_classes` distance classes of equal
#'    width (or with equal numbers of pairs of sites). Each coefficient is tested against
#'    its expectation under randomization (Cliff & Ord), two-sided. The coefficient of the
#'    first class (\eqn{I_1}{I1}) measures the strength of the spatial pattern, and the
#'    intercept is the midpoint of the first class whose coefficient is not significant at
#'    `level`.
#' 2. The Manhattan distance between each pair of correlograms,
#'    \eqn{M_{ij} = \sum_k |I_{ik} - I_{jk}| / k}{M_ij = sum_k |I_ik - I_jk| / k}, from 0
#'    for identical profiles to 2.
#' 3. The Pearson correlation between the abundances of each pair of species (matrix
#'    \eqn{R}{R}).
#' 4. A Mantel test between \eqn{M}{M} and \eqn{R}{R}, with species as replicates: the
#'    labels of the species of \eqn{R}{R} are permuted, and the p-value is two-sided.
#'
#' With `env`, the abundances are also partitioned by redundancy analysis into a pure
#' environmental fraction \[a\], a spatially structured environmental fraction \[b\], a
#' pure spatial fraction \[c\], and a residual \[d\], with adjusted \eqn{R^2}{R2}
#' (Peres-Neto et al. 2006). The abundances predicted by the pure spatial fraction are the
#' fitted values of the model with environment and space minus those of the model with
#' environment alone, and the same protocol is applied to them. If the variation
#' partitioning separates niche from neutral components, the pure spatial abundances should
#' meet the three predictions whatever the number of species that respond to the
#' environment; if they do not, the pure spatial fraction holds spatially structured
#' factors missing from `env`.
#'
#' Without `space`, the spatial predictors are principal coordinates of neighbour matrices
#' (PCNM, Borcard & Legendre 2002) built from `coords`: distances above `truncation` are
#' set to four times `truncation`, the matrix is double-centred, and the eigenvectors with
#' positive eigenvalues are kept, as in Diniz-Filho et al. (2012), only when their Moran's
#' I in the first distance class is above `mem_moran`. The default truncation is the
#' longest edge of the minimum spanning tree of the sites, so that every site is connected.
#' Diniz-Filho et al. (2012) used instead a distance close to the intercept of the
#' correlograms; give it in `truncation` to follow them.
#'
#' Species without variation in abundance have no correlogram and are left out, with a
#' warning. Abundances are analysed as given; transform them first if needed.
#'
#' @param comm A matrix or data frame of sites x species with abundances, species names in
#'   the columns. Missing values are not allowed.
#' @param coords A matrix or data frame of site coordinates, one row per site, in a
#'   projected system: distances are Euclidean. Sites are matched by name when `comm` and
#'   `coords` have names.
#' @param env Optional environmental predictors, one row per site, numeric columns. With
#'   `env`, the abundances are partitioned and the protocol is repeated on the abundances
#'   predicted by the pure spatial fraction.
#' @param space Optional spatial predictors, one row per site. `NULL` (the default) builds
#'   PCNM eigenvectors from `coords` when `env` is given.
#' @param n_classes Number of distance classes of the correlograms. `NULL` (the default)
#'   uses Sturges' rule on the number of pairs of sites; Diniz-Filho et al. (2012) used 20.
#' @param classes `"equal_width"` (the default), classes of equal width from 0 to the
#'   largest distance, or `"equal_frequency"`, classes with about the same number of pairs
#'   of sites.
#' @param truncation Truncation distance of the PCNM, in the units of `coords`. `NULL` (the
#'   default) uses the longest edge of the minimum spanning tree.
#' @param mem_moran PCNM eigenvectors are kept when their Moran's I in the first distance
#'   class is above this value (0.1, as in Diniz-Filho et al. 2012).
#' @param n_perm Number of permutations of the Mantel test.
#' @param level Significance level of the Moran's I coefficients, used for the intercept.
#' @return A list of class `neutral_correlograms` with `classes` (the bounds, midpoints and
#'   number of pairs of each distance class), `n_sites`, `level`, `observed` (the analysis of `comm`) and, with
#'   `env`, `partition` (the fractions, with `r2` and `r2_adjusted`), `partition_species` (the
#'   fractions of each species), `n_space` (the
#'   number of spatial predictors) and `spatial` (the analysis of the abundances predicted
#'   by the pure spatial fraction). Each analysis holds `correlograms` (species x classes of
#'   Moran's I), `p_values`, `species` (a data frame with \eqn{I_1}{I1} and the intercept
#'   of each species), `manhattan` and `correlation` (species x species matrices), and
#'   `mantel` (the correlation, its p-value and the means of the two matrices).
#' @references
#' Borcard, D., & Legendre, P. (2002). All-scale spatial analysis of ecological data by
#' means of principal coordinates of neighbour matrices. *Ecological Modelling*, 153,
#' 51--68. \doi{10.1016/S0304-3800(01)00501-4}
#'
#' Diniz-Filho, J. A. F., Siqueira, T., Padial, A. A., Rangel, T. F., Landeiro, V. L., &
#' Bini, L. M. (2012). Spatial autocorrelation analysis allows disentangling the balance
#' between neutral and niche processes in metacommunities. *Oikos*, 121, 201--210.
#' \doi{10.1111/j.1600-0706.2011.19563.x}
#'
#' Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006). Variation partitioning
#' of species data matrices: estimation and comparison of fractions. *Ecology*, 87,
#' 2614--2625. \doi{10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2}
#'
#' Sokal, R. R., & Wartenberg, D. E. (1983). A test of spatial autocorrelation analysis
#' using an isolation-by-distance model. *Genetics*, 105, 219--237.
#' \doi{10.1093/genetics/105.1.219}
#' @family environment and space
#' @seealso [plot_neutral_correlograms()] to draw the correlograms.
#' @examples
#' # simulated abundances on a 12 x 12 grid: smooth random surfaces for 8 species that
#' # drift independently, and 4 more species that also follow a west-east gradient
#' set.seed(2)
#' coords <- expand.grid(x = 1:12, y = 1:12)
#' near <- exp(-as.matrix(dist(coords)) / 2)
#' surface <- function() as.numeric(near %*% rnorm(nrow(coords)))
#' comm <- sapply(1:12, function(i) surface() + if (i > 8) coords$x else 0)
#' colnames(comm) <- paste0("sp", 1:12)
#' out <- neutral_correlograms(comm, coords, env = cbind(east = coords$x), n_classes = 10,
#'                             n_perm = 99)
#' out
#' @export
neutral_correlograms <- function(comm, coords, env = NULL, space = NULL, n_classes = NULL,
                                 classes = c("equal_width", "equal_frequency"),
                                 truncation = NULL, mem_moran = 0.1, n_perm = 999,
                                 level = 0.05) {
  cite_method("neutral_correlograms")
  classes <- match.arg(classes)
  comm <- correlogram_comm(comm)
  coords <- match_coords(coords, comm)
  if (nrow(coords) != nrow(comm)) {
    stop("`coords` has ", nrow(coords), " rows and `comm` has ", nrow(comm), " sites",
         call. = FALSE)
  }
  check_count(n_classes, "n_classes", min = 2, null_ok = TRUE)
  check_number(truncation, "truncation", lower = 0, open = TRUE, null_ok = TRUE)
  check_number(mem_moran, "mem_moran", lower = -1, upper = 1)
  check_count(n_perm, "n_perm")
  check_number(level, "level", lower = 0, upper = 1, open = TRUE)
  if (is.null(env) && !is.null(space)) {
    stop("`space` needs `env`: the spatial predictors are used only to partition the ",
         "abundances", call. = FALSE)
  }
  if (!is.null(env)) env <- check_env(env, comm)
  if (!is.null(space)) space <- check_env(space, comm, "`space`")
  dist <- as.matrix(stats::dist(coords))
  if (any(dist[upper.tri(dist)] == 0)) {
    stop("`coords` has sites at the same position", call. = FALSE)
  }
  cls <- correlogram_classes(dist, n_classes, classes)
  out <- list(classes = cls$table, n_sites = nrow(comm), level = level,
              observed = correlogram_protocol(comm, cls, level, n_perm))
  if (!is.null(env)) {
    if (is.null(space)) {
      space <- pcnm_vectors(dist, truncation, cls, mem_moran)
      if (is.null(space)) {
        stop("no PCNM eigenvector has Moran's I above `mem_moran` in the first distance ",
             "class; give `space` or a lower `mem_moran`", call. = FALSE)
      }
    }
    if (nrow(comm) <= ncol(env) + ncol(space) + 1) {
      stop("too few sites (", nrow(comm), ") for ", ncol(env), " environmental and ",
           ncol(space), " spatial predictors", call. = FALSE)
    }
    part <- correlogram_partition(comm, env, space)
    out$partition <- part$fractions
    out$partition_species <- part$species
    out$n_space <- ncol(space)
    pure <- part$pure
    varies <- apply(pure, 2, stats::var) > 1e-12 * pmax(apply(comm, 2, stats::var), 1)
    if (sum(varies) < 3) {
      warning("the pure spatial fraction predicts no variation for most species; its ",
              "correlograms are not analysed", call. = FALSE)
    } else {
      out$spatial <- correlogram_protocol(pure[, varies, drop = FALSE], cls, level, n_perm)
    }
  }
  structure(out, class = "neutral_correlograms")
}

#' `comm` as a numeric matrix of sites x species, without species that do not vary
#' @noRd
correlogram_comm <- function(comm) {
  check_numeric_columns(comm, "`comm`", "Abundances must be numbers.")
  comm <- as.matrix(comm)
  if (!is.numeric(comm)) stop("`comm` must be numbers", call. = FALSE)
  if (anyNA(comm)) stop("`comm` has missing values", call. = FALSE)
  if (any(is.infinite(comm))) stop("`comm` has infinite values", call. = FALSE)
  if (is.null(colnames(comm))) stop("`comm` needs species names in its columns", call. = FALSE)
  if (nrow(comm) < 5) stop("`comm` needs at least 5 sites", call. = FALSE)
  flat <- apply(comm, 2, stats::var) == 0
  if (any(flat)) {
    warning(sum(flat), " species without variation in abundance left out: ",
            toString(colnames(comm)[flat]), call. = FALSE)
    comm <- comm[, !flat, drop = FALSE]
  }
  if (ncol(comm) < 3) {
    stop("`comm` needs at least 3 species that vary in abundance", call. = FALSE)
  }
  comm
}

#' distance classes: the class of each pair of sites and a table of bounds
#' @noRd
correlogram_classes <- function(dist, n_classes, classes) {
  d <- dist[lower.tri(dist)]
  if (is.null(n_classes)) n_classes <- grDevices::nclass.Sturges(d)
  breaks <- if (classes == "equal_width") {
    seq(0, max(d), length.out = n_classes + 1)
  } else {
    unique(stats::quantile(d, seq(0, 1, length.out = n_classes + 1), names = FALSE))
  }
  breaks[1] <- 0
  breaks[length(breaks)] <- max(d)
  index <- matrix(0L, nrow(dist), ncol(dist))
  index[] <- findInterval(dist, breaks, rightmost.closed = TRUE, left.open = TRUE)
  diag(index) <- 0L
  k <- length(breaks) - 1
  pairs <- tabulate(index[lower.tri(index)], k)
  table <- data.frame(class = seq_len(k), lower = breaks[-(k + 1)], upper = breaks[-1],
                      midpoint = (breaks[-(k + 1)] + breaks[-1]) / 2, pairs = pairs)
  list(index = index, table = table, used = which(pairs > 0))
}

#' Moran's I of each column of `x` in each distance class, with two-sided p-values under
#' randomization (Cliff & Ord)
#' @noRd
moran_classes <- function(x, cls) {
  n <- nrow(x)
  z <- sweep(x, 2, colMeans(x))
  m2 <- colSums(z^2)
  b2 <- n * colSums(z^4) / m2^2
  k <- nrow(cls$table)
  coef <- p <- matrix(NA_real_, ncol(x), k, dimnames = list(colnames(x), NULL))
  for (j in cls$used) {
    w <- (cls$index == j) * 1
    s0 <- sum(w)
    s1 <- 2 * s0
    s2 <- sum((2 * rowSums(w))^2)
    cross <- colSums(z * (w %*% z))
    coef[, j] <- n / s0 * cross / m2
    e <- -1 / (n - 1)
    e2 <- (n * ((n^2 - 3 * n + 3) * s1 - n * s2 + 3 * s0^2) -
             b2 * ((n^2 - n) * s1 - 2 * n * s2 + 6 * s0^2)) /
      ((n - 1) * (n - 2) * (n - 3) * s0^2)
    v <- pmax(e2 - e^2, .Machine$double.eps)
    p[, j] <- 2 * stats::pnorm(-abs((coef[, j] - e) / sqrt(v)))
  }
  list(coef = coef, p = p)
}

#' the protocol of Diniz-Filho et al. (2012) on one matrix of abundances
#' @noRd
correlogram_protocol <- function(x, cls, level, n_perm) {
  mi <- moran_classes(x, cls)
  used <- cls$used
  cg <- mi$coef[, used, drop = FALSE]
  manhattan <- as.matrix(stats::dist(cg, method = "manhattan")) / length(used)
  correlation <- stats::cor(x)
  mids <- cls$table$midpoint[used]
  intercept <- apply(mi$p[, used, drop = FALSE], 1, function(p) {
    first <- which(p > level)[1]
    if (is.na(first)) NA_real_ else mids[first]
  })
  species <- data.frame(species = colnames(x), I1 = cg[, 1], p1 = mi$p[, used[1]],
                        intercept = intercept, row.names = NULL)
  list(correlograms = mi$coef, p_values = mi$p, species = species, manhattan = manhattan,
       correlation = correlation, mantel = correlogram_mantel(manhattan, correlation, n_perm))
}

#' Mantel test between two species x species matrices, permuting the species of the second
#' @noRd
correlogram_mantel <- function(a, b, n_perm) {
  low <- lower.tri(a)
  r <- stats::cor(a[low], b[low])
  s <- ncol(a)
  null <- vapply(seq_len(n_perm), function(i) {
    o <- sample.int(s)
    stats::cor(a[low], b[o, o][low])
  }, numeric(1))
  c(r = r, p_value = (1 + sum(abs(null) >= abs(r) - 1e-12)) / (n_perm + 1),
    mean_manhattan = mean(a[low]), mean_correlation = mean(b[low]))
}

#' PCNM eigenvectors with positive eigenvalues and Moran's I above `mem_moran` in the first
#' distance class; NULL when none is kept
#' @noRd
pcnm_vectors <- function(dist, truncation, cls, mem_moran) {
  if (is.null(truncation)) truncation <- mst_longest(dist)
  d <- dist
  d[d > truncation] <- 4 * truncation
  a <- -0.5 * d^2
  a <- sweep(a, 1, rowMeans(a))
  a <- sweep(a, 2, colMeans(a))
  e <- eigen(a, symmetric = TRUE)
  # the largest eigenvalue is positive, since the trace of the double-centred matrix is the
  # sum of the squared distances of the sites to their centroid
  keep <- e$values > max(e$values) * 1e-8
  vec <- e$vectors[, keep, drop = FALSE]
  colnames(vec) <- paste0("PCNM", seq_len(ncol(vec)))
  first <- moran_classes(vec, cls)$coef[, cls$used[1]]
  vec <- vec[, first > mem_moran, drop = FALSE]
  if (ncol(vec) == 0) NULL else vec
}

#' longest edge of the minimum spanning tree (Prim's algorithm on the distance matrix)
#' @noRd
mst_longest <- function(dist) {
  n <- nrow(dist)
  inside <- c(TRUE, rep(FALSE, n - 1))
  best <- dist[1, ]
  longest <- 0
  for (i in seq_len(n - 1)) {
    best[inside] <- Inf
    j <- which.min(best)
    longest <- max(longest, best[j])
    inside[j] <- TRUE
    best <- pmin(best, dist[j, ])
  }
  longest
}

#' fractions of variation by redundancy analysis and the abundances of the pure spatial
#' fraction
#' @noRd
correlogram_partition <- function(comm, env, space) {
  y <- sweep(comm, 2, colMeans(comm))
  total <- sum(y^2)
  n <- nrow(y)
  fit <- function(x) {
    q <- qr(cbind(1, x))
    list(fitted = qr.fitted(q, y), rank = q$rank - 1)
  }
  r2 <- function(f) sum(f$fitted^2) / total
  adj <- function(f) 1 - (1 - r2(f)) * (n - 1) / (n - f$rank - 1)
  fe <- fit(env)
  fs <- fit(space)
  fes <- fit(cbind(env, space))
  raw <- c(env = r2(fe), space = r2(fs), both = r2(fes))
  ad <- c(env = adj(fe), space = adj(fs), both = adj(fes))
  frac <- function(v) c(a = v[["both"]] - v[["space"]], b = v[["env"]] + v[["space"]] -
                          v[["both"]], c = v[["both"]] - v[["env"]], d = 1 - v[["both"]])
  fractions <- data.frame(fraction = c("a", "b", "c", "d"),
                          meaning = c("environment alone", "spatially structured environment",
                                      "space alone", "residual"),
                          r2 = frac(raw), r2_adjusted = frac(ad), row.names = NULL)
  # the same fractions for each species, from the sums of squares of its own column
  ss <- colSums(y^2)
  adj_species <- function(f) 1 - (1 - colSums(f$fitted^2) / ss) * (n - 1) / (n - f$rank - 1)
  ae <- adj_species(fe)
  as <- adj_species(fs)
  aes <- adj_species(fes)
  species <- data.frame(species = colnames(comm), a = aes - as, b = ae + as - aes,
                        c = aes - ae, d = 1 - aes, row.names = NULL)
  pure <- fes$fitted - fe$fitted
  dimnames(pure) <- dimnames(comm)
  list(fractions = fractions, species = species, pure = pure)
}

#' @export
print.neutral_correlograms <- function(x, digits = 3, ...) {
  show <- function(a, label) {
    m <- a$mantel
    cat(label, ": ", nrow(a$species), " species; mean Moran's I in the first class ",
        format(mean(a$species$I1), digits = digits), "\n", sep = "")
    cat("  mean correlation among abundances ", format(m[["mean_correlation"]], digits = digits),
        "; mean Manhattan distance among correlograms ",
        format(m[["mean_manhattan"]], digits = digits), "\n", sep = "")
    cat("  Mantel r (Manhattan x correlation) ", format(m[["r"]], digits = digits),
        ", p = ", format(m[["p_value"]], digits = digits), "\n", sep = "")
  }
  cat("<neutral_correlograms> ", nrow(x$classes), " distance classes\n", sep = "")
  show(x$observed, "Abundances")
  if (!is.null(x$partition)) {
    f <- x$partition
    cat("Adjusted fractions: ",
        paste0("[", f$fraction, "] ", format(f$r2_adjusted, digits = digits), collapse = ", "),
        " (", x$n_space, " spatial predictors)\n", sep = "")
    if (!is.null(x$spatial)) show(x$spatial, "Pure spatial abundances [c]")
  }
  cat("Under neutral dynamics: correlations near 0, similar correlograms, Mantel r near 0\n")
  invisible(x)
}

#' Plot the correlograms of neutral_correlograms()
#'
#' Draws the Moran's I correlogram of each species, for the observed abundances and, when
#' [neutral_correlograms()] was given `env`, for the abundances predicted by the pure
#' spatial fraction. Filled points are significant at `level`. Each correlogram is labelled
#' with its species name at its last distance class; the labels are placed by ggrepel when
#' it is installed, so that they do not overlap, and drawn in place otherwise.
#'
#' @param x The result of [neutral_correlograms()].
#' @param level Significance level for the filled points.
#' @param colour Colour of the lines and points, when `colour_species` is `FALSE`.
#' @param colour_species Give each species its own colour, in its line, points and label?
#'   The colours come from the default discrete scale of ggplot2; add
#'   [ggplot2::scale_colour_manual()] to the plot to choose them. Without `labels`, a legend
#'   shows the species.
#' @param labels Label each correlogram with its species name? Underscores in the names are
#'   shown as spaces.
#' @param label_size Size of the labels, in mm.
#' @return A ggplot object.
#' @family environment and space
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' set.seed(2)
#' coords <- expand.grid(x = 1:10, y = 1:10)
#' near <- exp(-as.matrix(dist(coords)) / 2)
#' comm <- sapply(1:6, function(i) as.numeric(near %*% rnorm(100)))
#' colnames(comm) <- paste0("sp", 1:6)
#' plot_neutral_correlograms(neutral_correlograms(comm, coords, n_classes = 8, n_perm = 9))
#' @export
plot_neutral_correlograms <- function(x, level = 0.05, colour = "#0072B2",
                                      colour_species = FALSE, labels = TRUE, label_size = 3) {
  need_ggplot("plot_neutral_correlograms()")
  .data <- ggplot2::.data
  if (!inherits(x, "neutral_correlograms")) {
    stop("`x` must come from neutral_correlograms()", call. = FALSE)
  }
  check_number(level, "level", lower = 0, upper = 1, open = TRUE)
  check_colours(colour, 1)
  check_flag(colour_species, "colour_species")
  check_flag(labels, "labels")
  check_number(label_size, "label_size", lower = 0, open = TRUE)
  long <- function(a, label) {
    used <- which(x$classes$pairs > 0)
    cg <- a$correlograms[, used, drop = FALSE]
    p <- a$p_values[, used, drop = FALSE]
    data.frame(species = rep(rownames(cg), times = ncol(cg)),
               distance = rep(x$classes$midpoint[used], each = nrow(cg)),
               moran = as.vector(cg), significant = as.vector(p) <= level, panel = label)
  }
  df <- long(x$observed, "Abundances")
  if (!is.null(x$spatial)) df <- rbind(df, long(x$spatial, "Pure spatial fraction [c]"))
  df$panel <- factor(df$panel, levels = unique(df$panel))
  df$label <- gsub("_", " ", df$species, fixed = TRUE)
  # with colour_species the colour is mapped to the species; otherwise it is fixed
  fixed <- if (colour_species) list() else list(colour = colour)
  text_colour <- if (colour_species) list() else list(colour = "grey20")
  p <- ggplot2::ggplot(df, ggplot2::aes(.data$distance, .data$moran, group = .data$species)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    do.call(ggplot2::geom_line, c(list(alpha = if (colour_species) 0.8 else 0.6), fixed)) +
    do.call(ggplot2::geom_point,
            c(list(mapping = ggplot2::aes(shape = .data$significant)), fixed)) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16),
                                name = paste0("p <= ", level)) +
    ggplot2::facet_wrap(~panel) +
    ggplot2::labs(x = "Distance", y = "Moran's I") +
    ggplot2::theme_bw()
  if (colour_species) {
    p <- p + ggplot2::aes(colour = .data$label) +
      ggplot2::labs(colour = "Species") +
      if (labels) ggplot2::guides(colour = "none")
  }
  if (!labels) return(p)
  # one label per species and panel, at the end of its correlogram, with room on the right
  ends <- df[df$distance == max(df$distance), ]
  span <- diff(range(df$distance))
  # room on the right that grows with the longest name, so that the labels need not be
  # pushed back over the lines
  room <- min(1.5, 0.1 + 0.022 * max(nchar(ends$label)) * label_size / 3)
  ticks <- pretty(range(df$distance))
  p <- p + ggplot2::scale_x_continuous(breaks = ticks[ticks <= max(df$distance)],
                                       expand = ggplot2::expansion(mult = c(0.05, room)))
  if (has_ggrepel()) {
    p + do.call(ggrepel::geom_text_repel, c(list(
      mapping = ggplot2::aes(label = .data$label), data = ends, size = label_size,
      direction = "y", hjust = 0, nudge_x = 0.04 * span,
      xlim = c(max(df$distance) + 0.03 * span, NA), segment.colour = "grey60",
      segment.size = 0.3, min.segment.length = 0, max.overlaps = Inf, seed = 1,
      show.legend = FALSE), text_colour))
  } else {
    p + do.call(ggplot2::geom_text, c(list(
      mapping = ggplot2::aes(label = .data$label), data = ends, size = label_size, hjust = 0,
      nudge_x = 0.02 * span, show.legend = FALSE), text_colour))
  }
}

#' Per-species diagnostics of neutral_correlograms()
#'
#' Tabulates, for each species, the quantities that enter the protocol of Diniz-Filho et al.
#' (2012). The protocol tests neutrality at the level of the assemblage: species are the
#' replicates of one Mantel test, and a single species has no test of its own, since a
#' species that tracks a spatially structured environment and one limited by dispersal can
#' have the same correlogram. These diagnostics therefore describe how each species enters
#' the overall result; they do not classify species as neutral or niche-driven.
#'
#' For each species, the table has:
#'
#' * `I1`, `p1` and `intercept`: Moran's I in the first distance class, its p-value, and the
#'   midpoint of the first class whose coefficient is not significant.
#' * `a`, `b`, `c` and `d` (with `env`): the adjusted fractions of the variation of the
#'   species explained by environment alone, by spatially structured environment, by space
#'   alone, and left unexplained, from the same models as the partition of the assemblage.
#' * `partners` and `partner_names`: the number and names of the other species whose
#'   correlogram is similar (Manhattan distance below `threshold`) and whose abundances are
#'   correlated with those of the species (Pearson correlation with a p-value below `level`
#'   after adjustment by `adjust` over all pairs; see below for the test). Diniz-Filho et al. (2012) expected such
#'   groups of species when some respond to a common factor, and gave 0.2 as a rough
#'   critical value of the Manhattan distance among correlograms.
#' * `mantel_r` and `mantel_p`: the correlation between the row of the species in the matrix
#'   of Manhattan distances and its row in the matrix of correlations, and its two-sided
#'   p-value from permutations of the species. A negative value means that the species is
#'   more correlated with the species whose correlograms resemble its own.
#'
#' Spatial autocorrelation reduces the effective number of sites, so that the usual test of
#' a correlation between two autocorrelated surfaces gives p-values that are too small. With
#' `correction = "clifford"` (the default), each correlation is tested with the effective
#' number of sites of Clifford et al. (1989), \eqn{n' = 1 + 1/\hat\sigma^2_r}{n' = 1 +
#' 1/var(r)}, where \eqn{\hat\sigma^2_r = (n + \sum_k n_k I_{x}(k) I_{y}(k)) / n^2}{var(r) =
#' (n + sum_k n_k Ix(k) Iy(k)) / n^2}, \eqn{n_k}{n_k} is the number of ordered pairs of sites
#' in distance class \eqn{k}{k}, and \eqn{I_x(k)}{Ix(k)} and \eqn{I_y(k)}{Iy(k)} are the
#' Moran's I of the two species in that class, already in the correlograms. `"none"` uses
#' the number of sites. The same table is given for the abundances predicted by the pure
#' spatial fraction, where the tests of the correlations are less meaningful, since those
#' abundances are combinations of a few spatial predictors.
#'
#' @param object The result of [neutral_correlograms()].
#' @param threshold Manhattan distance below which two correlograms are counted as similar.
#' @param level Significance level of the correlations among abundances. `NULL` (the
#'   default) uses the level given to [neutral_correlograms()].
#' @param adjust Method of [stats::p.adjust()] for the p-values of the correlations.
#' @param correction `"clifford"` (the default) tests the correlations among abundances with
#'   the effective number of sites of Clifford et al. (1989); `"none"` with the number of
#'   sites.
#' @param n_perm Number of permutations of the per-species Mantel correlations.
#' @param ... Not used.
#' @return A list of class `summary.neutral_correlograms` with `observed` and, with `env`,
#'   `spatial`, data frames with one row per species, and the settings used.
#' @references
#' Clifford, P., Richardson, S., & Hémon, D. (1989). Assessing the significance of the
#' correlation between two spatial processes. *Biometrics*, 45, 123--134.
#' \doi{10.2307/2532039}
#'
#' Diniz-Filho, J. A. F., Siqueira, T., Padial, A. A., Rangel, T. F., Landeiro, V. L., &
#' Bini, L. M. (2012). Spatial autocorrelation analysis allows disentangling the balance
#' between neutral and niche processes in metacommunities. *Oikos*, 121, 201--210.
#' \doi{10.1111/j.1600-0706.2011.19563.x}
#' @family environment and space
#' @examples
#' set.seed(2)
#' coords <- expand.grid(x = 1:12, y = 1:12)
#' near <- exp(-as.matrix(dist(coords)) / 2)
#' surface <- function() as.numeric(near %*% rnorm(nrow(coords)))
#' comm <- sapply(1:8, function(i) surface() + if (i > 5) coords$x else 0)
#' colnames(comm) <- paste0("sp", 1:8)
#' out <- neutral_correlograms(comm, coords, env = cbind(east = coords$x), n_classes = 10,
#'                             n_perm = 99)
#' summary(out, n_perm = 99)
#' @export
summary.neutral_correlograms <- function(object, threshold = 0.2, level = NULL,
                                         adjust = "holm", correction = c("clifford", "none"),
                                         n_perm = 999, ...) {
  chkDots(...)
  correction <- match.arg(correction)
  check_number(threshold, "threshold", lower = 0, open = TRUE)
  if (is.null(level)) level <- object$level
  check_number(level, "level", lower = 0, upper = 1, open = TRUE)
  adjust <- match.arg(adjust, stats::p.adjust.methods)
  check_count(n_perm, "n_perm")
  n <- object$n_sites
  table <- function(a) {
    s <- a$species
    m <- a$manhattan
    r <- a$correlation
    k <- nrow(m)
    # p-values of the Pearson correlations among abundances, with the effective number of
    # sites of Clifford et al. (1989) from the correlograms, adjusted over all pairs
    eff <- matrix(n, k, k)
    if (correction == "clifford") {
      used <- which(object$classes$pairs > 0)
      cg <- a$correlograms[, used, drop = FALSE]
      ordered_pairs <- 2 * object$classes$pairs[used]
      var_r <- (n + cg %*% (ordered_pairs * t(cg))) / n^2
      eff <- pmin(n, pmax(3, 1 + 1 / var_r))
    }
    t <- r * sqrt((eff - 2) / pmax(1 - r^2, .Machine$double.eps))
    p <- 2 * stats::pt(-abs(t), eff - 2)
    low <- lower.tri(p)
    p[low] <- stats::p.adjust(p[low], adjust)
    p[upper.tri(p)] <- t(p)[upper.tri(p)]
    diag(p) <- 1
    linked <- m < threshold & p < level
    diag(linked) <- FALSE
    s$partners <- rowSums(linked)
    s$partner_names <- vapply(seq_len(k), function(i) {
      toString(colnames(m)[linked[i, ]])
    }, character(1))
    # the contribution of each species to the Mantel correlation, against permutations of
    # the species of the correlation matrix
    row_cor <- function(rr) {
      vapply(seq_len(k), function(i) stats::cor(m[i, -i], rr[i, -i]), numeric(1))
    }
    s$mantel_r <- row_cor(r)
    null <- vapply(seq_len(n_perm), function(j) {
      o <- sample.int(k)
      row_cor(r[o, o])
    }, numeric(k))
    null <- matrix(null, nrow = k)
    s$mantel_p <- (1 + rowSums(abs(null) >= abs(s$mantel_r) - 1e-12)) / (n_perm + 1)
    s
  }
  out <- list(observed = table(object$observed), threshold = threshold, level = level,
              adjust = adjust, correction = correction, n_sites = n,
              mantel = object$observed$mantel)
  if (!is.null(object$partition_species)) {
    out$observed <- merge(out$observed, object$partition_species, by = "species",
                          sort = FALSE)
  }
  if (!is.null(object$spatial)) {
    out$spatial <- table(object$spatial)
    out$spatial_mantel <- object$spatial$mantel
  }
  structure(out, class = "summary.neutral_correlograms")
}

#' @export
print.summary.neutral_correlograms <- function(x, digits = 2, ...) {
  show <- function(s, label, mantel) {
    cat(label, " (Mantel r ", format(mantel[["r"]], digits = digits), ", p = ",
        format(mantel[["p_value"]], digits = digits), ")\n", sep = "")
    cols <- intersect(c("species", "I1", "p1", "intercept", "a", "b", "c", "d", "partners",
                        "mantel_r", "mantel_p", "partner_names"), names(s))
    s <- s[, cols]
    num <- vapply(s, is.numeric, logical(1)) & names(s) != "partners"
    s[num] <- lapply(s[num], function(v) round(v, digits + 1))
    print(s, row.names = FALSE)
  }
  cat("<summary.neutral_correlograms> ", nrow(x$observed), " species, ", x$n_sites,
      " sites\n", sep = "")
  cat("partners: similar correlograms (Manhattan < ", x$threshold,
      ") and correlated abundances (", x$adjust, "-adjusted p < ", x$level,
      if (x$correction == "clifford") ", effective number of sites of Clifford et al. 1989",
      ")\n", sep = "")
  show(x$observed, "Abundances", x$mantel)
  if (!is.null(x$spatial)) show(x$spatial, "Pure spatial abundances [c]", x$spatial_mantel)
  cat("Diagnostics of each species, not tests of neutrality: the protocol tests the",
      "assemblage as a whole\n")
  invisible(x)
}

#' whether ggrepel is installed (a function, so that tests can mock it)
#' @noRd
has_ggrepel <- function() requireNamespace("ggrepel", quietly = TRUE)

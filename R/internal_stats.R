#' The statistics of the internal structure of summary_stats(), with `internal = TRUE`: how
#' sites and species differ in their contribution to the metacommunity, summarised so that the
#' names never depend on the sites or species. Contributions to beta diversity follow Legendre
#' & De Cáceres (2013): the total variance of the Hellinger-transformed abundances of the sites
#' with individuals, split into the share of each site (LCBD) and of each species (SCBD).
#' Correlations need three values or more with some variance, and are NA otherwise
#' @noRd
internal_stats <- function(comm, env = NULL, coords = NULL) {
  shares <- beta_contributions(comm)
  c(site_internal(comm, env, coords, shares), species_internal(comm, env, shares))
}

#' the statistics of internal_stats() among sites: the spread of richness and of the
#' contribution to beta diversity, and how both go with the environmental distinctiveness of
#' the site (distance of its environment to the mean) and its isolation (mean distance to the
#' other sites)
#' @noRd
site_internal <- function(comm, env, coords, shares) {
  out <- c(int_alpha_sd = NA_real_, int_alpha_env = NA_real_, int_alpha_isolation = NA_real_,
           int_lcbd_cv = NA_real_, int_lcbd_alpha = NA_real_, int_lcbd_env = NA_real_,
           int_lcbd_isolation = NA_real_)
  richness <- rowSums(comm > 0)
  if (nrow(comm) > 1) out[["int_alpha_sd"]] <- stats::sd(richness)
  distinct <- if (!is.null(env)) abs(env - mean(env))
  isolation <- if (!is.null(coords)) site_isolation(coords)
  if (!is.null(env)) out[["int_alpha_env"]] <- safe_cor(richness, distinct)
  if (!is.null(coords)) out[["int_alpha_isolation"]] <- safe_cor(richness, isolation)
  if (is.null(shares)) return(out)
  lcbd <- shares$lcbd
  used <- shares$sites
  out[["int_lcbd_cv"]] <- stats::sd(lcbd) / mean(lcbd)
  out[["int_lcbd_alpha"]] <- safe_cor(lcbd, richness[used])
  if (!is.null(env)) out[["int_lcbd_env"]] <- safe_cor(lcbd, distinct[used])
  if (!is.null(coords)) out[["int_lcbd_isolation"]] <- safe_cor(lcbd, isolation[used])
  out
}

#' the statistics of internal_stats() among species: how their contribution to beta diversity,
#' their abundance where present and the breadth and marginality of their realised niche go
#' with their occupancy, over the species present
#' @noRd
species_internal <- function(comm, env, shares) {
  out <- c(int_scbd_cv = NA_real_, int_scbd_occupancy = NA_real_,
           int_abundance_occupancy = NA_real_, int_breadth_occupancy = NA_real_,
           int_marginality_occupancy = NA_real_)
  totals <- colSums(comm)
  present <- totals > 0
  occupancy <- colMeans(comm > 0)[present]
  if (!is.null(shares)) {
    scbd <- shares$scbd[present]
    if (length(scbd) > 1) out[["int_scbd_cv"]] <- stats::sd(scbd) / mean(scbd)
    out[["int_scbd_occupancy"]] <- safe_cor(scbd, occupancy)
  }
  # mean abundance where present: with 0/1 data it is 1 for every species and has no variance
  where <- totals[present] / colSums(comm > 0)[present]
  out[["int_abundance_occupancy"]] <- safe_cor(log(where), occupancy)
  if (!is.null(env) && any(present)) {
    w <- sweep(comm[, present, drop = FALSE], 2, totals[present], "/")
    position <- drop(env %*% w)
    breadth <- sqrt(pmax(colSums(w * outer(env, position, "-")^2), 0))
    out[["int_breadth_occupancy"]] <- safe_cor(breadth, occupancy)
    out[["int_marginality_occupancy"]] <- safe_cor(abs(position - mean(env)), occupancy)
  }
  out
}

#' local and species contributions to beta diversity (Legendre & De Cáceres 2013) of the
#' sites with individuals, from Hellinger-transformed abundances: a list with `lcbd` (one per
#' site used), `scbd` (one per species, 0 for those absent) and `sites`, the rows used; NULL
#' with fewer than two such sites or no variation among them
#' @noRd
beta_contributions <- function(comm) {
  sums <- rowSums(comm)
  sites <- which(sums > 0)
  if (length(sites) < 2) return(NULL)
  hellinger <- sqrt(comm[sites, , drop = FALSE] / sums[sites])
  squares <- sweep(hellinger, 2, colMeans(hellinger))^2
  total <- sum(squares)
  if (total <= .Machine$double.eps) return(NULL)
  list(lcbd = rowSums(squares) / total, scbd = colSums(squares) / total, sites = sites)
}

#' mean distance of each site to the others, from its coordinates
#' @noRd
site_isolation <- function(coords) {
  d <- as.matrix(stats::dist(as.matrix(coords)))
  if (nrow(d) < 2) return(rep(NA_real_, nrow(d)))
  rowSums(d) / (nrow(d) - 1)
}

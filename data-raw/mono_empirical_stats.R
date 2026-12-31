# Package A, question 7, comparison with field data: the measures, computed by the same function
# on simulated and on real communities. Criteria: dev/criterios-comparacao-empirica.md.
#
# y  sites x species, abundance or cover; no empty site, no empty species
# z  sites x species, trait of each population (log scale in real data), NA where not measured
# x  gradient, one value per site
stat_groups <- list(
  composition = c("richness", "beta", "occupancy_sd", "evenness", "dominance"),
  gradient = c("env_r2", "breadth", "centre_sd"),
  trait = c("itv_share", "cor_within", "cor_between", "cor_product", "cor_sd"))

adj_r2 <- function(y, x) {
  q <- qr(cbind(1, x))
  y <- scale(y, scale = FALSE)
  1 - (1 - sum(qr.fitted(q, y)^2) / sum(y^2)) * (nrow(y) - 1) / (nrow(y) - q$rank)
}

cor0 <- function(a, b) {
  if (length(a) < 3 || stats::sd(a) == 0 || stats::sd(b) == 0) NA_real_ else stats::cor(a, b)
}

empirical_stats <- function(y, z, x) {
  stopifnot(all(rowSums(y) > 0), all(colSums(y) > 0), length(x) == nrow(y), !anyNA(x))
  x <- (x - mean(x)) / stats::sd(x)
  p <- y / rowSums(y)
  s <- rowSums(y > 0)
  h <- -rowSums(ifelse(p > 0, p * log(p), 0))
  occupancy <- colMeans(y > 0)
  # niche of each species along the gradient, weighted by its relative abundance
  w <- t(t(p) / colSums(p))
  centre <- colSums(w * x)
  breadth <- sqrt(pmax(colSums(w * outer(x, centre, "-")^2), 0))
  out <- c(richness = mean(s) / ncol(y),                # the same as the mean occupancy
           beta = mean(vegan::vegdist(p, "bray")),
           occupancy_sd = stats::sd(occupancy),
           evenness = if (any(s > 1)) mean(h[s > 1] / log(s[s > 1])) else NA,
           dominance = mean(apply(p, 1, max)),
           env_r2 = adj_r2(sqrt(p), cbind(x, x^2)),
           breadth = mean(breadth[colSums(y > 0) > 1]),
           centre_sd = stats::sd(centre))
  if (is.null(z)) return(out)
  long <- data.frame(z = as.numeric(z), x = rep(x, ncol(y)),
                     sp = rep(seq_len(ncol(y)), each = nrow(y)))
  long <- long[!is.na(long$z), ]
  mean_z <- stats::ave(long$z, long$sp)
  z_in <- long$z - mean_z
  x_in <- long$x - stats::ave(long$x, long$sp)
  within <- cor0(z_in, x_in)
  sp <- unique(long$sp)
  between <- cor0(mean_z[match(sp, long$sp)], centre[sp])
  n_pop <- table(long$sp)
  each <- vapply(names(n_pop)[n_pop >= 5], function(k) {
    i <- long$sp == as.integer(k)
    cor0(long$z[i], long$x[i])
  }, 1)
  c(out, itv_share = sum(z_in^2) / sum((long$z - mean(long$z))^2),
    cor_within = abs(within), cor_between = abs(between), cor_product = within * between,
    cor_sd = if (sum(!is.na(each)) > 1) stats::sd(each, na.rm = TRUE) else NA)
}

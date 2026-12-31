# Package A, question 16: the design of the stream networks of Green et al. (2022,
# doi:10.5061/dryad.2fqz612qw, CC0) and the measures, the same for simulated and real data.
# Criteria: dev/criterios-riachos-pergunta-16.md. The data are not versioned.
source("data-raw/mono_empirical_stats.R")

not_insect_genera <- c("Capniidae", "Chironomidae", "Muscidae", "Blephariceridae", "Arachnida",
  "Euhirudinea", "Hirudinea", "Hydra", "Hypsibius", "Nematomorpha", "Nemertea", "Oligochaeta",
  "Ostracoda", "Pisidium", "Planorbidae", "Pleuroceridae", "Turbellaria")

# Sites, position and environment; composition only with composition = TRUE ----
read_streams <- function(dir, composition = FALSE) {
  dir <- file.path(dir, "streams_green2022")
  e <- utils::read.csv(file.path(dir, "dave.matt.env.full.12.29.19.csv"),
                       fileEncoding = "UTF-8-BOM")
  y <- utils::read.csv(file.path(dir, "sp.density.update.12.28.19.csv"), check.names = FALSE)
  e$Site <- trimws(e$Site)
  y$Site <- trimws(y$Site)
  e <- e[e$Network %in% c("CASCADE", "EVO", "RAE", "ROCK") & e$Site %in% y$Site, ]
  e <- e[order(e$Network, e$Head.river.dist), ]
  stopifnot(nrow(e) == 79, !anyDuplicated(y$Site))
  # DO is left out: its median in the Rae network, 26 mg/L, is not possible in water
  v <- cbind(e[c("Temp", "Conductivity", "pH")], discharge = sqrt(e$Discharge.Mean),
             chlorophyll = log(e$Chlorophyll.mean))
  stopifnot(all(is.finite(as.matrix(v))))
  pca <- stats::prcomp(v, scale. = TRUE)
  y <- as.matrix(y[match(e$Site, y$Site), !names(y) %in% c("Site", not_insect_genera)])
  stopifnot(!anyNA(y), all(y >= 0))
  y <- y[, colSums(y) > 0]
  out <- list(site = e$Site, network = e$Network, head = e$Head.river.dist,
              lake = log(1 + e$River.dist.lake), x = pca$x[, 1], x2 = pca$x[, 2],
              env = v, pca = pca, n_taxa = ncol(y))
  if (composition) out$y <- y
  out
}

# Position: closeness to the headwater, standardized within the network ----
upstream <- function(head, network) {
  -stats::ave(head, network, FUN = function(h) (rank(h) - mean(rank(h))) / stats::sd(rank(h)))
}

# Distance, on the gradient, between a site and the mean niche centre of its species, with the
# centres calculated without the site. Species found nowhere else do not count ----
mismatch <- function(y, x) {
  p <- y / rowSums(y)
  x <- (x - mean(x)) / stats::sd(x)
  total <- colSums(p)
  weighted <- colSums(p * x)
  vapply(seq_len(nrow(p)), function(i) {
    rest <- total - p[i, ]
    ok <- p[i, ] > 0 & rest > 1e-12
    if (!any(ok)) return(NA_real_)
    centre <- (weighted[ok] - p[i, ok] * x[i]) / rest[ok]
    abs(sum(p[i, ok] * centre) / sum(p[i, ok]) - x[i])
  }, 1)
}

residual <- function(v, network, covariates) {
  out <- rep(NA_real_, length(v))
  ok <- !is.na(v)
  out[ok] <- stats::lm.fit(stats::model.matrix(~ network + covariates)[ok, ], v[ok])$residuals
  out
}
partial <- function(v, up, network, covariates) {
  ok <- !is.na(v)
  if (sum(ok) < 20 || stats::sd(v[ok]) == 0) return(NA_real_)
  up[!ok] <- NA
  stats::cor(residual(v, network, covariates), residual(up, network, covariates),
             use = "complete.obs")
}

position_names <- c("t_mismatch", "t_richness", "t_dominance", "t_lcbd", "t_step", "d_env_r2")
position_stats <- function(y, x, head, network) {
  up <- upstream(head, network)
  covariates <- cbind(x, x^2)
  p <- y / rowSums(y)
  h <- scale(sqrt(p), scale = FALSE)
  i <- which(diff(as.integer(factor(network))) == 0)       # pairs of neighbours along the river
  step <- 1 - rowSums(pmin(p[i, , drop = FALSE], p[i + 1, , drop = FALSE]))
  upper <- up > 0
  c(t_mismatch = partial(mismatch(y, x), up, network, covariates),
    t_richness = partial(rowSums(y > 0), up, network, covariates),
    t_dominance = partial(apply(p, 1, max), up, network, covariates),
    t_lcbd = partial(rowSums(h^2), up, network, covariates),
    t_step = cor0(step, up[i]),
    d_env_r2 = adj_r2(sqrt(p[upper, ]), covariates[upper, ]) -
      adj_r2(sqrt(p[!upper, ]), covariates[!upper, ]))
}

# Package A, question 16: the paired tributaries of Milesi and Melo (2026,
# doi:10.6084/m9.figshare.29314493) and the paired measures, the same for simulated and real
# data. HT flows into a small stream, MT of the same size into a large one; 9 basins with one of
# each. Criteria: dev/criterios-riachos-pergunta-16.md. The data are not versioned.
source("data-raw/stream_design.R")

# Environment of the 18 tributaries and of the 18 streams that receive them (PA for HT, GA for
# MT); composition only with composition = TRUE ----
read_tributaries <- function(dir, composition = FALSE) {
  dir <- file.path(dir, "tributaries_milesi2026")
  e <- utils::read.csv(file.path(dir, "abio.csv"), row.names = 1)
  v <- as.matrix(e[c("Temp", "O2", "Condu", "Vel", "pH", "Prof", "Larg")])
  own <- c(paste0("HT", 1:9), paste0("MT", 1:9))
  into <- c(paste0("PA", 1:9), paste0("GA", 1:9))
  stopifnot(own %in% rownames(v), into %in% rownames(v), !anyNA(v[own, ]))
  pca <- stats::prcomp(v[own, ], scale. = TRUE)
  # width and depth describe size, so the receiving streams are placed without them
  small <- c("Temp", "O2", "Condu", "Vel", "pH")
  z <- scale(v[own, ])
  into_z <- scale(v[into, ], attr(z, "scaled:center"), attr(z, "scaled:scale"))
  into_z[, setdiff(colnames(v), small)] <- z[, setdiff(colnames(v), small)]
  out <- list(site = own, basin = rep(1:9, 2), type = rep(c("HT", "MT"), each = 9),
              x = pca$x[, 1], x2 = pca$x[, 2], pca = pca, env = v[own, ],
              x_into = as.numeric(into_z %*% pca$rotation[, 1]))
  y <- t(as.matrix(utils::read.table(file.path(dir, "head.csv"), header = TRUE)))[own, ]
  out$n_taxa <- ncol(y)
  out$count <- unname(rowSums(y))                             # published in the script
  if (composition) out$y <- y
  out
}

# Paired measures, HT minus MT: rows 1 to 9 are HT and 10 to 18 the MT of the same basins ----
pair_names <- c("d_mismatch", "d_richness", "d_dominance", "d_lcbd", "d_beta", "d_nested")
pair_stats <- function(y, x) {
  ht <- 1:9
  mt <- 10:18
  p <- y / rowSums(y)
  h <- scale(sqrt(p), scale = FALSE)
  a <- y > 0
  s <- rowSums(a)
  m <- mismatch(y, x)
  sor <- as.matrix(vegan::vegdist(a * 1, "bray"))
  beta <- function(i) mean(sor[i, i][lower.tri(diag(9))])
  shared <- rowSums(a[ht, ] & a[mt, ])
  c(d_mismatch = mean(m[ht] - m[mt], na.rm = TRUE),
    d_richness = mean(log(s[ht] / s[mt])),
    d_dominance = mean(apply(p, 1, max)[ht] - apply(p, 1, max)[mt]),
    d_lcbd = mean(rowSums(h^2)[ht] - rowSums(h^2)[mt]) / mean(rowSums(h^2)),
    d_beta = beta(ht) - beta(mt),
    d_nested = mean(shared / s[ht] - shared / s[mt]))
}

# The real network, traced from Figure S1 by tributary_map.py: a pool of points of the channels
# with the distances travelled downstream between them (metres) and the straight-line distances.
# Basins 6 and 8 have their labels changed between the figure and the table of the environment:
# with the change the altitudes agree (error of 28 m instead of 54 m) ----
map_basin <- c(1:5, 8, 7, 6, 9)                      # basin of the map of each basin of the table
read_network <- function(dir, n_pool = 1500L, seed = 1L) {
  dir <- file.path(dir, "tributaries_milesi2026", "map")
  s <- utils::read.csv(file.path(dir, "sites.csv"))
  n <- utils::read.csv(file.path(dir, "nodes.csv"))
  down <- match(n$down, n$node)
  depth <- n$to_outlet_m
  own <- match(s$node[match(paste0(rep(c("HT", "MT"), each = 9), map_basin), s$site)], n$node)
  # receiving stream: the one of the map for HT; for MT, the first at least 4 pixels wide
  into <- match(s$receiver[match(n$node[own], s$node)], n$node)
  for (k in 10:18) while (n$width_px[into[k]] < 4) into[k] <- down[into[k]]
  xy <- cbind(n$utm_e, n$utm_n)                               # SIRGAS 2000, UTM 22S
  near <- apply(vapply(own, function(k) sqrt((xy[, 1] - xy[k, 1])^2 + (xy[, 2] - xy[k, 2])^2),
                       numeric(nrow(n))), 1, min)
  set.seed(seed)
  # half of the points close to the sites, where the immigrants come from, half anywhere up to
  # 15 km
  other <- setdiff(which(near < 15000), c(own, into))
  half <- (n_pool - 36L) %/% 2L
  a <- sample(other, half, prob = exp(-near[other] / 1500))
  pool <- c(own, into, a, sample(setdiff(other, a), n_pool - 36L - half))
  # confluence where the paths of two points meet, from the numbering of the subtrees
  children <- split(seq_len(nrow(n)), factor(down, seq_len(nrow(n))))
  first <- last <- integer(nrow(n))
  clock <- 0L
  stack <- which(is.na(down))
  while (length(stack)) {
    i <- stack[length(stack)]
    if (first[i] == 0L) {
      clock <- clock + 1L
      first[i] <- clock
      stack <- c(stack, children[[i]])
    } else {
      stack <- stack[-length(stack)]
      if (last[i] == 0L) last[i] <- clock
    }
  }
  fork <- lengths(children) > 1L
  meet <- matrix(NA_real_, n_pool, n_pool)                    # NA: different outlets
  for (r in seq_len(n_pool)) {
    i <- pool[r]
    path <- i
    while (!is.na(down[i])) {
      i <- down[i]
      if (fork[i] || i %in% pool || is.na(down[i])) path <- c(path, i)
    }
    for (k in rev(path)) {
      meet[r, first[pool] >= first[k] & first[pool] <= last[k]] <- depth[k]
    }
  }
  travel <- depth[pool] - meet
  travel[is.na(travel)] <- Inf
  list(own = 1:18, into = 19:36, near = near[pool], large = n$width_px[pool] >= 4,
       down = travel, straight = as.matrix(stats::dist(xy[pool, ])), lon = n$lon[pool],
       lat = n$lat[pool])
}

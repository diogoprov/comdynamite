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

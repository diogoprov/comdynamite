# Package A, question 7: readers of the two field data sets (not versioned), with the cleaning
# decided in dev/criterios-comparacao-empirica.md before any value was seen. With
# traits = FALSE the traits are not returned (and, for brans, their file is not opened).
# Each returns y (sites x species), z (log trait, NA where not measured) and e (gradients).
read_brans <- function(dir, traits = FALSE) {
  read <- function(k) {
    f <- list.files(file.path(dir, "cladocera_brans2017"), paste0("data", k, "_"),
                    full.names = TRUE)
    utils::read.delim(f, check.names = FALSE)
  }
  flip <- function(d) {
    m <- t(as.matrix(d[-1]))
    colnames(m) <- d$Species
    m[rownames(m) != "PL4_GRE", ]                           # no cladoceran in this pond
  }
  y <- flip(read(2))
  stopifnot(!anyNA(y), all(y >= 0), nrow(y) == 83)
  urban <- read(3)
  e <- as.matrix(urban[match(rownames(y), urban$PONDCODE), -1])
  stopifnot(!anyNA(e))
  z <- NULL
  if (traits) {
    z <- flip(read(1))[rownames(y), colnames(y)]
    cat("Body size below 0:", sum(z < 0), "; present without size:", sum(y > 0 & z <= 0),
        "; size without frequency, left out:", sum(y == 0 & z > 0), "\n")
    z[z <= 0 | y == 0] <- NA                                # 0 stands for absence
    z <- log(z)
    z <- z[, colSums(y) > 0]
  }
  list(y = y[, colSums(y) > 0], z = z, e = e, group = rep("all", nrow(y)))
}

read_tundra <- function(dir, traits = FALSE, trait = "SLA") {
  d <- utils::read.csv(file.path(dir, "tundra_abrego2025", "Kilpisjarvi_plant_data.csv"))
  gradients <- c("elevation", "pisr_7", "scd", "moist_mean_summer", "T1_mean", "T3_FDD",
                 "T3_GDD3", "T3_max")
  site <- d[!duplicated(d$site), c("site", "region", gradients)]
  d <- unique(d[c("site", "species", "cvr", "n_inds", "SLA", "median_height")])
  stopifnot(all(d$cvr > 0))
  # repeated rows of a species in a plot: cover is added, traits are means weighted by the
  # number of individuals (equal weights where it is missing)
  key <- interaction(d$site, d$species, drop = TRUE, sep = "|")
  pooled <- function(v) {
    w <- ifelse(is.na(d$n_inds), 1, d$n_inds) * !is.na(v)
    a <- tapply(ifelse(is.na(v), 0, v) * w, key, sum) / tapply(w, key, sum)
    ifelse(is.finite(a), a, NA)
  }
  first <- match(levels(key), key)
  p <- data.frame(site = d$site[first], species = d$species[first],
                  cvr = as.numeric(tapply(d$cvr, key, sum)))
  for (k in c("SLA", "median_height")) {
    p[[k]] <- as.numeric(pooled(d[[k]]))
    if (traits) cat(k, "not positive:", sum(p[[k]] <= 0, na.rm = TRUE), "\n")
    p[[k]][which(p[[k]] <= 0)] <- NA
  }
  n <- tapply(!is.na(p[[trait]]), p$species, sum)
  sp <- names(n)[n >= 10]
  p <- p[p$species %in% sp, ]
  y <- z <- matrix(NA_real_, nrow(site), length(sp), dimnames = list(site$site, sp))
  y[cbind(p$site, p$species)] <- p$cvr
  z[cbind(p$site, p$species)] <- log(p[[trait]])
  y[is.na(y)] <- 0                                          # species not recorded in the plot
  keep <- rowSums(y) > 0
  cat("Plots:", sum(keep), "; species:", length(sp), "\n")
  list(y = y[keep, ], z = if (traits) z[keep, ], e = as.matrix(site[keep, gradients]),
       group = site$region[keep])
}

read_field <- function(data_set, dir, ...) {
  switch(data_set, brans = read_brans(dir, ...), tundra = read_tundra(dir, ...),
         stop("unknown data set: ", data_set))
}

# First axis of the standardized gradients
axis1 <- function(e) stats::prcomp(e, scale. = TRUE)$x[, 1]

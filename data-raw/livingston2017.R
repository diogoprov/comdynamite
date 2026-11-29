# Protists in microcosm landscapes (data/livingston2017.rda), from the Dryad deposit of
# Livingston et al. (2017, Journal of Animal Ecology 86: 501-510, doi:10.1111/1365-2656.12639),
# doi:10.5061/dryad.79hb8, version of 2018-01-09, under CC0. The three files used are copied in
# data-raw/livingston2017/ unchanged: the counts by patch (species.all_annotated_w_environment.csv,
# semicolon-separated with carriage returns), the coordinates of the 100 patches in the order of
# each block of 100 rows (space.csv) and the points used for the K-cross functions of the
# article (kcross_all.csv, one point per occupied patch, labelled by replicate, disturbance and
# week, e.g. "1H2"). The deposit also holds species_occupancy.csv (summaries) and
# ecofunk_raw.xlsx (chlorophyll and ammonium), not used here.
# Checks: every block of 100 rows has one replicate, week and treatment; the layout of seeded
# patches is the same within a replicate; and the presences of the counts match the points of
# kcross_all.csv except for six of about 5000: Paramecium at patch (10, 10) in 3M2 and 3H2 only
# in the counts and in 3M4 only in the points, Colpidium at (10, 10) in 3H2 and 3H3 only in the
# points, and Didinium at (4, 1) in 2N6 only in the points. The counts are kept as they are.
# Run from the root of the package: Rscript data-raw/livingston2017.R
read_cr <- function(path, sep) {
  lines <- strsplit(gsub("\r\n?", "\n", readChar(path, file.size(path), useBytes = TRUE)),
                    "\n")[[1]]
  utils::read.csv(text = lines[nzchar(lines)], sep = sep)
}

build_livingston <- function(dir = "data-raw/livingston2017") {
  x <- read_cr(file.path(dir, "species.all_annotated_w_environment.csv"), ";")
  space <- read_cr(file.path(dir, "space.csv"), ",")
  block <- rep(seq_len(nrow(x) / 100), each = 100)
  same <- tapply(paste(x$replicate_ID_number, x$weeks, x$treatment), block,
                 function(v) length(unique(v)) == 1)
  stopifnot(nrow(x) == 3900, nrow(space) == 100, all(same))
  disturbance <- c(no_disturbance = "none", intermediate_disturbance = "intermediate",
                   high_disturbance = "high")[x$treatment]
  out <- data.frame(
    replicate = x$replicate_ID_number,
    disturbance = factor(disturbance, c("none", "intermediate", "high")),
    week = x$weeks,
    patch = rep(seq_len(100), length.out = nrow(x)),
    x = rep(space$x, length.out = nrow(x)),
    y = rep(space$y, length.out = nrow(x)),
    seeded = x$Resource == "seed",
    didinium = ifelse(x$Didinium == "", NA, x$Didinium == "present"),
    paramecium = x$Paramecium,
    colpidium = x$Colpidium
  )
  layout <- tapply(paste(out$seeded, out$patch), out$replicate,
                   function(v) length(unique(v)) == 100)
  stopifnot(all(layout), !anyNA(out$didinium[out$week > 2]), all(is.na(out$didinium[out$week == 2])))
  out
}

compare_kcross <- function(out, dir = "data-raw/livingston2017") {
  k <- read_cr(file.path(dir, "kcross_all.csv"), ",")
  code <- c(none = "N", intermediate = "M", high = "H")
  lab <- paste0(out$replicate, code[as.character(out$disturbance)], out$week)
  key <- paste(lab, out$x, out$y)
  points <- function(m) unique(paste(k$l, k$x, k$y)[k$mark == m])
  present <- list(p = key[out$paramecium > 0], c = key[out$colpidium > 0],
                  d = key[out$didinium %in% TRUE])
  lapply(stats::setNames(names(present), names(present)), function(m) {
    list(counts_only = setdiff(present[[m]], points(m)),
         points_only = setdiff(points(m), present[[m]]))
  })
}

if (sys.nframe() == 0) {
  livingston2017 <- build_livingston()
  str(compare_kcross(livingston2017))
  usethis::use_data(livingston2017, overwrite = TRUE, compress = "xz")
}

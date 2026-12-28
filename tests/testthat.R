library(testthat)
library(comdynamite)

# CRAN asks for a check of at most 10 minutes, and the whole suite takes about 6 of them on
# its Windows machine. There, only the files below run: the engine, its options, the analyses
# and the checks of the input. Everywhere else (NOT_CRAN = "true", as in the five platforms of
# GitHub Actions and with devtools) every file runs.
on_cran <- c(
  "accessors", "analytic", "assembly", "checks", "coexistence-mechanisms", "colonisation",
  "column-classes", "components", "damocles", "detection", "dispersal-kernel",
  "dispersal-time", "dormancy", "dynamics", "evolution-mv", "food-web-rates",
  "habitat-loss", "habitat-selection", "herodotools", "history-rates", "initial-mean",
  "landscape-points", "lottery-mv", "maladaptation", "mc-data", "measurement", "niche-axes",
  "parallel", "pcc", "pcps", "persistence", "phylo-beta", "pool-initial", "rigid", "river",
  "simulate_individuals", "species-match", "storage-effect", "surrogates", "trait-means",
  "trait-ou", "traits-external", "traits-mv", "trophic-lottery", "trophic-stats",
  "turnover-rates", "two-class", "validation-analysis", "validation-evol",
  "validation-inference", "validation-sim", "validation-traits", "wright"
)
all_files <- identical(tolower(Sys.getenv("NOT_CRAN")), "true")

test_check("comdynamite",
           filter = if (!all_files) paste0("^(", paste(on_cran, collapse = "|"), ")$"))

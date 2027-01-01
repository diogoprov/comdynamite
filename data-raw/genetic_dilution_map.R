# Genetic dilution: when do more maladapted species help the dominant one?
# Map over the form and width of competition, immigration and environmental distance, with the
# immigrants per species fixed. Criteria: dev/criterios-diluicao-mapa.md. All data are simulated.
#
#   Rscript data-raw/genetic_dilution_map.R        PILOT=1 for its own seeds; CORES, JOBS
#
# Individual-based engine: sexual, infinitesimal, with the genetic variance free. Writes
# dilution_map.rds in JOBS. genetic_dilution_map_analysis.R reads it.

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "14"))
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"), if (pilot) "map_pilot" else "map")
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)
reps <- if (pilot) 8 else 48
seed0 <- 19e6 + if (pilot) 5e5 else 0
alpha_intra <- 0.01
d <- 0.1                       # emigration
r_max <- 5
sigma2 <- 100
var_g <- 6                     # of the immigrants
var_e <- 14
n_steps <- 400
flows <- c(1.6, 6.4, 12.8) / (1 - d)   # immigrants of each species per step
dists <- c(10, 15)
species <- c(1, 4, 8)
levels <- c(0.9, 0.75, 0.5, 0.3, 0.15) # competition between populations 15 apart, same variance

# Forms of competition ----
# Effect on an individual of another one whose phenotype is larger by u. In `inferior` the larger
# phenotype, that of the immigrants, is the weaker competitor; in `superior`, the stronger
kernels <- list(none = function(u, c) 0 * u + 1,
                gaussian = function(u, c) exp(-u^2 / (2 * c^2)),
                flat = function(u, c) exp(-(u / c)^4),
                peaked = function(u, c) exp(-abs(u) / c),
                inferior = function(u, c) 2 * stats::plogis(-u / c),
                superior = function(u, c) 2 * stats::plogis(u / c))
# mean over two populations whose means differ by `gap`, v the sum of their phenotypic variances
between <- function(form, c, gap, v) {
  u <- seq(-8, 8, length.out = 2001)
  sum(kernels[[form]](gap + u * sqrt(v), c) * stats::dnorm(u)) / sum(stats::dnorm(u))
}
v0 <- 2 * (var_g + var_e)
width_of <- function(form, level) {
  if (form == "none") return(1)
  stats::uniroot(function(c) between(form, c, 15, v0) / between(form, c, 0, v0) - level,
                 c(0.3, 400), tol = 1e-8)$root
}
forms <- rbind(data.frame(form = "none", level = 1),
               expand.grid(form = c("gaussian", "flat", "peaked"), level = levels),
               data.frame(form = "inferior", level = c(0.75, 0.5, 0.3)),
               data.frame(form = "superior", level = c(1.25, 1.5, 1.7)))
forms$form <- as.character(forms$form)
forms$width <- mapply(width_of, forms$form, forms$level)
# a population of variance var_g + var_e competes with itself as without the kernel
forms$height <- mapply(function(f, c) 1 / between(f, c, 0, v0), forms$form, forms$width)

# One island ----
run_island <- function(seed, form, width, height, k, flow, dist) {
  set.seed(seed)
  kernel <- kernels[[form]]
  sp <- rep(1L, 300)           # the first species starts adapted
  a <- stats::rnorm(300, 0, sqrt(var_g))
  out <- NULL
  for (t in seq_len(n_steps)) {
    z <- a + stats::rnorm(length(a), 0, sqrt(var_e))
    crowd <- if (form == "none") alpha_intra * length(z) else {
      alpha_intra * height * colSums(kernel(outer(z, z, "-"), width))
    }
    fecundity <- r_max * exp(-z^2 / (2 * sigma2)) / (1 + crowd)
    mother <- rep(seq_along(z), stats::rpois(length(z), (1 - d) * fecundity))
    father <- mother
    for (i in unique(sp[mother])) {
      pool <- which(sp == i)
      of_i <- which(sp[mother] == i)
      father[of_i] <- pool[sample.int(length(pool), length(of_i), TRUE, fecundity[pool])]
    }
    arrive <- stats::rpois(k, flow)
    sp <- c(sp[mother], rep(seq_len(k), arrive))
    a <- c((a[mother] + a[father]) / 2 + stats::rnorm(length(mother), 0, sqrt(var_g / 2)),
           stats::rnorm(sum(arrive), dist, sqrt(var_g)))
    if (t > n_steps / 2 && t %% 10 == 0) {
      size <- tabulate(sp, k)
      top <- which.max(size)
      out <- rbind(out, c(lag = mean(a[sp == top]) / dist, n = size[top],
                          g = stats::var(a[sp == top])))
    }
  }
  colMeans(out)
}

# Run ----
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"),
                           ..., "\n")
plan <- merge(expand.grid(rep = seq_len(reps), species = species, flow = flows, dist = dists),
              forms)
stamp("start", nrow(plan), "islands")
out <- parallel::mclapply(seq_len(nrow(plan)), function(i) {
  with(plan[i, ], run_island(seed0 + i, form, width, height, species, flow, dist))
}, mc.cores = cores)
saveRDS(list(runs = cbind(plan, do.call(rbind, out)), forms = forms),
        file.path(jobs_dir, "dilution_map.rds"))
stamp("end")

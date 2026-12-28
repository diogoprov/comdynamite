# Internal results that no other test pinned down, found by changing one operator or constant
# of the engine at a time (data-raw/bughunt_mutants.R): each expectation is computed by hand,
# from the equations of the help, and fails for the changed code.

test_that("immigrants_selected() gives the moments of the immigrants, source by source", {
  em <- cbind(a = c(10, 4, 0), b = c(0, 6, 8))
  za <- cbind(a = c(40, 52, 70), b = c(30, 55, 61))
  pa <- za + cbind(c(1, -2, 0), c(0, 3, -1))
  vg <- cbind(c(2, 3, 9), c(9, 4, 5))
  e <- c(45, 50, 58)
  width <- c(120, 200)
  kernel <- matrix(c(0, 0.7, 0.3, 0.4, 0, 0.6, 0.5, 0.5, 0), 3, byrow = TRUE)
  out <- immigrants_selected(em, za, pa, e, width, kernel, vg)
  for (s in 1:2) for (i in 1:3) {
    flow <- em[, s] * kernel[, i] * exp(-(pa[, s] - e[i])^2 / (2 * width[s]))
    share <- flow / sum(flow)
    mean <- sum(share * za[, s])
    expect_equal(out$lambda[i, s], sum(flow))
    expect_equal(out$mean[i, s], mean)
    expect_equal(out$phenotype[i, s], sum(share * pa[, s]))
    expect_equal(out$variance[i, s], sum(share * vg[, s]))
    expect_equal(out$between[i, s], sum(share * (za[, s] - mean)^2))
  }
  # without emigrants every value is that of the residents, and nothing arrives
  none <- immigrants_selected(0 * em, za, pa, e, width, kernel, vg)
  expect_equal(none[c("lambda", "mean", "between", "phenotype", "variance")],
               list(lambda = unname(0 * em), mean = unname(za), between = unname(0 * em),
                    phenotype = unname(pa), variance = unname(vg)), ignore_attr = TRUE)
})

test_that("variance_update_sexual() follows the recursion of Bulmer (1971) by hand", {
  ev <- list(vm = c(0.5, 0.2), nu = 0.8)
  g <- cbind(c(4, 6), c(3, 5))
  d <- cbind(c(-1, -0.5), c(-0.2, 0))
  n <- cbind(c(20, 50), c(10, 100))
  width <- cbind(c(100, 100), c(60, 60))
  for (f in c(1, 0.25)) {
    out <- variance_update_sexual(g, d, n, width, ev, 1:2, f)
    keep <- (1 - 1 / (2 * 0.8 * n))^f
    genic <- (g - d) * keep + f * rep(ev$vm, each = 2)
    linkage <- d * keep * 0.5^f - (1 - 0.5^f) * g^2 / width
    expect_equal(out$d, linkage)
    expect_equal(out$g, genic + linkage)
  }
  # positive disequilibrium does not arise, whatever the start
  expect_equal(variance_update_sexual(g, abs(d) + 1, n, width, ev, 1:2, 1)$d, 0 * d)
})

test_that("the trophic multipliers and their slopes are those of the functions given", {
  trait <- list(has = c(FALSE, TRUE), axis = rbind(c(NA, NA), c(1L, 1L)),
                lo = rbind(c(NA, NA), c(0, 0)), hi = rbind(c(NA, NA), c(10, 10)),
                consumption = list(NULL, function(z) 1 + z^2),
                vulnerability = list(NULL, function(z) exp(-z / 5)))
  x <- cbind(c(3, 4), c(2, 7))
  out <- trophic_trait_multipliers(x, trait, 1:2)
  expect_equal(out$consumption, cbind(1, 1 + x[, 2]^2))
  expect_equal(out$vulnerability, cbind(1, exp(-x[, 2] / 5)))
  expect_equal(out$d_consumption, cbind(0, 2 * x[, 2]), tolerance = 1e-6)
  expect_equal(out$d_vulnerability, cbind(0, -exp(-x[, 2] / 5) / 5), tolerance = 1e-6)
  # an individual against the background of its site
  field <- list(intake = cbind(c(1, 2), c(3, 4)), busy = cbind(c(0.1, 0.2), c(0.3, 0.4)),
                interf = cbind(c(0, 0.5), c(0.6, 0.7)), pressure = cbind(c(5, 6), c(7, 8)))
  rate <- trophic_class_rate(x, field, trait, 1:2)
  gain <- function(z, i) (1 + z^2) * field$intake[i, 2] /
    (1 + (1 + z^2) * field$busy[i, 2] + field$interf[i, 2])
  loss <- function(z, i) exp(-z / 5) * field$pressure[i, 2]
  slope <- function(f, z, i) (f(z + 1e-4, i) - f(z - 1e-4, i)) / 2e-4
  for (i in 1:2) {
    z <- x[i, 2]
    expect_equal(rate$w[i, 2], gain(z, i) - loss(z, i))
    expect_equal(rate$consumption[i, 2], slope(gain, z, i), tolerance = 1e-6)
    expect_equal(rate$vulnerability[i, 2], -slope(loss, z, i), tolerance = 1e-6)
  }
})

test_that("the per capita result of trophic_lambda() is the abundance divided by its start", {
  troph <- list(handling = matrix(0.1, 2, 2), efficiency = matrix(0.3, 2, 2),
                attack = rbind(c(0, 0), c(0.2, 0)), consumer = c(FALSE, TRUE), dt = 0.5,
                mortality = c(0, 0.4))
  n <- cbind(c(20, 5), c(4, 9))
  intake <- 0.3 * 0.2 * n[, 1] / (1 + 0.2 * 0.1 * n[, 1])
  growth <- exp((intake - 0.4) * 0.5)
  expect_equal(trophic_lambda(n, n, troph, 1:2)[, 2], n[, 2] * growth)
  expect_equal(trophic_lambda(n, 0 * n + 1, troph, 1:2, per_capita = TRUE)[, 2], growth)
})

test_that("a niche of infinite breadth has no cost of the variance, by population too", {
  p <- cbind(c(40, 50), c(40, 50))
  r <- evolution_growth_cells(p, c(45, 45), c(10, Inf), c(3, 4), cbind(c(4, 9), c(4, 9)))
  expect_equal(r[, 2], c(4, 4))
  expect_equal(r[, 1], 3 * sqrt(100 / c(104, 109)) * exp(-25 / (2 * c(104, 109))))
})

test_that("species without variance cannot start away from their optimum, however little", {
  sites <- c("s1", "s2")
  species <- c("a", "b")
  pool <- matrix(c(40, 40, 60, 60), 2, dimnames = list(sites, species))
  given <- pool
  given[1, "b"] <- 60.5
  start <- function(given, pool, fixed) {
    initial_means(list(initial_mean = given), pool, sites, species, fixed)
  }
  expect_error(start(given, pool, c(FALSE, TRUE)), "keep their optimum")
  expect_equal(start(given, pool, c(TRUE, FALSE)), given)
  # with several traits, a change in any of them counts
  deep <- function(x, y) array(c(x, y), c(2, 2, 2), dimnames = list(sites, species, NULL))
  expect_error(start(deep(pool, given), deep(pool, pool), c(FALSE, TRUE)), "keep their optimum")
  expect_equal(start(deep(pool, given), deep(pool, pool), c(TRUE, FALSE)), deep(pool, given))
})

# the state of the engine, as an environment that the internal steps read and change
engine_state <- function(...) list2env(list(...), parent = asNamespace("comdynamite"))

test_that("seeds mix with the residents in proportion to their numbers", {
  # two species of three are alive; the first site is resident, the second empty
  n <- cbind(c(6, 0), c(5, 8))
  added <- cbind(c(2, 4), c(15, 0))
  three <- function(a, b) cbind(a, c(-9, -9), b, deparse.level = 0)
  w <- cbind(c(0.75, 1), c(0.25, 1))
  one <- engine_state(
    n = n, added = added, m = 2, k = 2, alive = c(1, 3),
    z = three(c(40, NA), c(50, 52)), pool_mean = three(c(44, 45), c(60, 61)),
    vg = three(c(4, NA), c(6, 7)), pool_g = three(c(2, 3), c(1, 1)),
    vd = three(c(-1, NA), c(-2, -3)), imm_share = three(c(0.4, 0), c(0.8, 0.5)),
    ev = list(two_class = TRUE, dyn = TRUE, sexual = TRUE),
    found = function(from, k, cells, cols) from[cells])
  mc_seed_traits(one)
  expect_equal(one$z, three(c(41, 45), c(57.5, 52)))
  expect_equal(one$vg, three(c(3.5, 3), c(2.25, 7)))
  expect_equal(one$vd, three(c(-0.75, 0), c(-0.5, -3)))
  expect_equal(one$imm_share, three(c(0.3, 0), c(0.2, 0.5)))

  axes <- function(x, y) array(c(x, y), c(2, 3, 2))
  several <- engine_state(
    n = n, added = added, m = 2, k = 2, alive = c(1, 3),
    z = axes(three(c(40, NA), c(50, 52)), three(c(4, NA), c(5, 6))),
    pool_mean = axes(three(c(44, 45), c(60, 61)), three(c(8, 9), c(1, 2))),
    imm_share = three(c(0.4, 0), c(0.8, 0.5)),
    ev = list(q = 2, two_class = TRUE, founder = FALSE))
  mc_seed_traits_mv(several)
  expect_equal(several$z, axes(three(c(41, 45), c(57.5, 52)), three(c(5, 9), c(2, 6))))
  expect_equal(several$imm_share, one$imm_share)
})

test_that("residents and immigrants grow and are selected as two classes, with plasticity", {
  share <- cbind(c(0.25, 0), c(0.5, 0.4))
  z_i <- cbind(c(52, 40), c(41, 47))
  za <- cbind(c(46, 45), c(44, 50))
  z_r <- (za - share * z_i) / (1 - share)
  b <- c(0.5, 0.2)
  plastic <- outer(c(53, 47) - 50, b)
  sigma <- c(6, 8)
  ve <- c(1, 3)
  g <- cbind(c(4, 5), c(3, 2))
  cl <- share > 0
  gauss <- function(z, v) {
    s2 <- rep(sigma^2, each = 2)
    rep(c(5, 4), each = 2) * sqrt(s2 / (s2 + v)) *
      exp(-(c(53, 47) - z - plastic)^2 / (2 * (s2 + v)))
  }
  for (dyn in c(TRUE, FALSE)) {
    g_now <- if (dyn) g else cbind(c(4, 4), c(3, 3))
    v <- g_now + rep(ve, each = 2)
    width <- v + rep(sigma^2, each = 2)
    st <- engine_state(
      m = 2, k = 2, alive = 1:2, n = matrix(10, 2, 2), imm_share = share, imm_z = z_i,
      fixed_z = c(FALSE, FALSE), za = za, ga = g, g = g_now, e_now = c(53, 47),
      r_now = matrix(-1, 2, 2), live = matrix(TRUE, 2, 2), width = width,
      troph_fed = NULL,
      ev = list(ref = 50, b = b, ve = ve, g = c(4, 3), sigma = sigma, r_max = c(5, 4),
                dyn = dyn, per = 2))
    mc_classes_growth(st)
    expect_equal(st$r_now, ifelse(cl, (1 - share) * gauss(z_r, v) + share * gauss(z_i, v), -1))
    mc_classes_select(st)
    d_r <- c(53, 47) - z_r - plastic
    d_i <- c(53, 47) - z_i - plastic
    w_r <- (1 - share) * exp(-d_r^2 / (2 * width))
    w_i <- share * exp(-d_i^2 / (2 * width))
    after <- (w_r * (z_r + g_now * d_r / width / 2) + w_i * (z_i + g_now * d_i / width / 2)) /
      (w_r + w_i)
    expect_equal(st$za, ifelse(cl, after, za))
    expect_equal(st$imm_share, matrix(0, 2, 2))
  }
})

test_that("each class feels the trophic field with the phenotype it expresses", {
  trait <- list(has = c(FALSE, TRUE), axis = rbind(c(NA, NA), c(1L, 1L)),
                lo = rbind(c(NA, NA), c(0, 0)), hi = rbind(c(NA, NA), c(100, 100)),
                consumption = list(NULL, function(z) 1 + z / 10),
                vulnerability = list(NULL, function(z) exp(-z / 50)))
  field <- list(intake = matrix(0.2, 2, 2), busy = matrix(0.3, 2, 2),
                interf = matrix(0.1, 2, 2), pressure = matrix(0.5, 2, 2))
  plastic <- cbind(c(3, -3), c(6, -2))
  z_res <- cbind(c(44, 45), c(47, 53))
  z_imm <- cbind(c(52, 40), c(41, 47))
  st <- engine_state(
    cl = matrix(TRUE, 2, 2), live = matrix(TRUE, 2, 2), e_now = c(53, 47), z_res = z_res,
    z_imm = z_imm, plastic = plastic, q_cl = matrix(0.25, 2, 2), width = matrix(60, 2, 2),
    g = matrix(4, 2, 2), ev = list(per = 1), alive = 1:2, imm_share = matrix(0.25, 2, 2),
    za = z_res, troph_fed = list(field = field), troph = list(trait = trait, dt = 0.5))
  mc_classes_select(st)
  class_of <- function(z, share) {
    x <- z + plastic
    fed <- trophic_class_rate(x, field, trait, 1:2)
    d <- c(53, 47) - x
    list(w = share * exp(-d^2 / 120 + fed$w * 0.5),
         z = z + 4 * d / 60 + 4 * 0.5 * (fed$consumption + fed$vulnerability))
  }
  r <- class_of(z_res, 0.75)
  i <- class_of(z_imm, 0.25)
  expect_equal(st$za, (r$w * r$z + i$w * i$z) / (r$w + i$w))
})

test_that("gene flow weights residents and immigrants, and founders lose 1 / (2k)", {
  st <- engine_state(
    m = 2, k = 2, alive = 1:2, lottery = FALSE, frozen = FALSE,
    res = cbind(c(6, 0), c(5, 0)), imm_m = cbind(c(2, 4), c(15, 1)),
    za = cbind(c(40, NA), c(50, NA)), pa = cbind(c(42, NA), c(53, NA)),
    ga = cbind(c(4, NA), c(6, NA)), da = cbind(c(-1, NA), c(-2, NA)),
    zi = cbind(c(44, 45), c(60, 61)), p_imm = cbind(c(50, 46), c(57, 63)),
    vi = cbind(c(2, 8), c(1, 3)), vi_d = cbind(c(-3, -4), c(-1, -2)),
    between = cbind(c(0, 5), c(0, 7)),
    found = function(from, k, cells, cols, g_cells) from[cells] + g_cells[cells] / 100,
    z = matrix(NA_real_, 2, 2), vg = matrix(NA_real_, 2, 2), vd = matrix(NA_real_, 2, 2),
    ev = list(dyn = TRUE, sexual = TRUE))
  mc_flow_merge(st)
  expect_equal(st$za, cbind(c(41, 45.13), c(57.5, 61.1)))
  expect_equal(st$pa_now, cbind(c(44, 46), c(56, 63)))
  expect_equal(st$ga, cbind(c(3.5, 7), c(2.25, 1.5)))
  expect_equal(st$da, cbind(c(-1.5, -3.5), c(-1.25, -1)))
})

test_that("survivors of a lottery lose variance and disequilibrium as a sample of the adults", {
  set.seed(11) # binomial survivors and the drift of their means
  n <- cbind(c(20, 30), c(24, 40))
  ga <- cbind(c(4, 5), c(3, 2))
  da <- cbind(c(-1, -0.5), c(-0.3, -0.2))
  st <- engine_state(
    m = 2, k = 2, alive = 1:2, lottery = TRUE, troph = NULL, troph_fed = NULL, n = n,
    start = n, r_now = matrix(2, 2, 2), mortality = 0.5, za = matrix(50, 2, 2), ga = ga,
    da = da, pa = matrix(50, 2, 2), frozen = FALSE,
    ev = list(dyn = TRUE, sexual = TRUE, nu = 0.4))
  mc_step_reproduce(st)
  expect_true(all(st$surv > 1 & st$surv < n))
  x <- 1 / st$surv - 1 / n
  expect_equal(st$g_surv, ga * (1 - x / (2 * 0.4)))
  expect_equal(st$d_surv, da * (1 - x / (2 * 0.4)))
  # the drift of the means has variance g x / nu: the same draws, scaled
  set.seed(11)
  stats::rbinom(4, n, 0.5)
  expect_equal(st$z_surv, 50 + sqrt(ga * x / 0.4) * matrix(stats::rnorm(4), 2))
  # with a constant variance, each species has its own
  st$ev <- list(g = c(4, 1), nu = 0.4)
  st$n <- n
  set.seed(11)
  mc_step_reproduce(st)
  expect_equal(st$z_surv, 50 + sqrt(rep(c(4, 1), each = 2) * x / 0.4) * matrix(
    {
      set.seed(11)
      stats::rbinom(4, n, 0.5)
      stats::rnorm(4)
    }, 2))
})

test_that("after a lottery, survivors and recruits are weighted by their numbers", {
  surv <- cbind(c(6, 0), c(5, 0))
  rec <- cbind(c(2, 4), c(15, 1))
  n_new <- surv + rec
  z_surv <- cbind(c(40, NA), c(50, NA))
  za <- cbind(c(44, 45), c(60, 61))
  g_surv <- cbind(c(4, NA), c(6, NA))
  ga <- cbind(c(2, 8), c(1, 3))
  d_surv <- cbind(c(-1, NA), c(-2, NA))
  da <- cbind(c(-3, -4), c(-1, -2))
  part <- function(old, new) (surv * ifelse(surv > 0, old, 0) + rec * new) / n_new
  ev <- list(dyn = TRUE, sexual = TRUE, nu = Inf, sigma = c(6, 8), ve = c(1, 2), ref = 50,
             b = c(0.5, 0.2), vm = c(0.1, 0.2))
  state <- function(frozen) {
    st <- engine_state(
      m = 2, k = 2, alive = 1:2, surv = surv, rec = rec, n_new = n_new, z_surv = z_surv,
      za = za, g_surv = g_surv, ga = ga, d_surv = d_surv, da = da, frozen = frozen,
      extra_v = matrix(0, 2, 2), no_drift = matrix(FALSE, 2, 2), e_now = c(53, 47),
      vg = ga, vd = da, ev = ev)
    mc_recruit_traits(st)
    st
  }
  still <- state(TRUE)
  expect_equal(still$za, part(z_surv, za))
  expect_equal(still$pa, part(z_surv, za) + outer(c(3, -3), c(0.5, 0.2)))
  expect_equal(still$ga, part(g_surv, ga))
  expect_equal(still$da, part(d_surv, da))
  # the variance then changes by the share of the recruits, a whole generation if all are new
  moving <- state(FALSE)
  g <- part(g_surv, ga)
  up <- variance_update_sexual(g, part(d_surv, da), n_new, g + rep(c(37, 66), each = 2), ev,
                               1:2, rec / n_new)
  expect_equal(moving$ga, up$g)
  expect_equal(moving$da, up$d)
})

test_that("the immigrants among the recruits keep their share and take the drift", {
  share <- cbind(c(0.5, 0), c(0.2, 0.4))
  rec <- cbind(c(2, 4), c(0, 1))
  n_new <- cbind(c(8, 4), c(5, 1))
  left <- cbind(c(0.125, 0), c(0, 0.4))
  imm_z <- cbind(c(44, 45), c(60, 61))
  st <- engine_state(imm_share = share, imm_z = imm_z, rec = rec, n_new = n_new, alive = 1:2,
                     za_pool = matrix(50, 2, 2), zr = cbind(c(51, 52), c(53, 54)))
  mc_recruit_classes(st)
  expect_equal(st$imm_z, cbind(c(45, 45), c(60, 65)))
  expect_equal(st$imm_share, left)

  set.seed(5) # the drift of the recruits
  z2 <- array(c(imm_z, imm_z / 10), c(2, 2, 2))
  ev <- list(q = 2, two_class = TRUE, nu = 1, fixed = c(FALSE, FALSE), L = list(diag(2), diag(2)))
  deep <- engine_state(
    imm_share = share, imm_z = z2, rec = rec, n_new = n_new, alive = 1:2, za = z2,
    z_surv = z2, surv = n_new - rec, extra_v = array(0, c(2, 2, 2)),
    no_drift = matrix(FALSE, 2, 2), e_now = NULL, ev = ev,
    mv_phenotype = function(ev, za, e, alive) za)
  mc_recruit_traits_mv(deep)
  drift <- deep$recruited$drift
  expect_true(all(drift[cbind(c(1, 2), c(1, 2), c(1, 2))] != 0))
  both <- array(share > 0 & rec > 0, c(2, 2, 2))
  expect_equal(deep$imm_z, ifelse(both, z2 + drift, z2))
  expect_equal(deep$imm_share, left)
})

test_that("habitat selection with a lottery and evolution compares the expected rates", {
  ev <- list(dyn = TRUE, sigma = c(6, 8), ve = c(1, 2), r_max = c(5, 4), ref = 50,
             b = c(0.5, 0.2), env = function(step) c(53, 47) + (step == 3))
  zero <- matrix(0, 2, 2)
  troph <- list(attack = zero, handling = zero, efficiency = zero, consumer = c(FALSE, FALSE),
                dt = 1, mortality = c(0, 0), deterministic = TRUE, ricker = FALSE)
  n <- cbind(c(30, 4), c(20, 0)) # offspring
  surv <- cbind(c(5, 3), c(6, 0))
  za <- cbind(c(46, 45), c(44, NA))
  ga <- cbind(c(4, 5), c(3, NA))
  z_surv <- cbind(c(47, 44), c(42, NA))
  g_surv <- cbind(c(3, 6), c(2, NA))
  st <- list(ev = ev, alive = 1:2, m = 2, k = 2, step = 2, n_steps = 3, troph = troph, n = n,
             za = za, ga = ga, pool_mean = matrix(55, 2, 2), pool_g = matrix(2, 2, 2),
             lottery = TRUE, microsites = c(31, 40), surv = surv, z_surv = z_surv,
             g_surv = g_surv, mortality = 0.6)
  fit <- mc_habitat_rates(st)
  z <- cbind(c(46, 45), c(44, 55))
  g <- cbind(c(4, 5), c(3, 2))
  e <- c(54, 48)
  growth <- function(z, g, j, s) {
    v <- g + ev$ve[s]
    s2 <- ev$sigma[s]^2
    ev$r_max[s] * sqrt(s2 / (s2 + v)) *
      exp(-(e[j] - z - ev$b[s] * (e[j] - 50))^2 / (2 * (s2 + v)))
  }
  # with a constant variance, each species has its own
  st$ev <- c(ev[names(ev) != "dyn"], list(g = c(4, 1)))
  fixed <- mc_habitat_rates(st)
  st$ev$dyn <- TRUE
  st$ga <- st$g_surv <- cbind(c(4, 4), c(1, 1))
  expect_equal(fixed, mc_habitat_rates(st))
  for (j in 1:2) {
    q <- min(1, (c(31, 40)[j] - sum(surv[j, ])) / sum(n[j, ]))
    here <- surv[j, ] + q * n[j, ]
    w <- ifelse(here > 0, surv[j, ] / here, 0)
    old <- function(x) ifelse(is.na(x[j, ]), 0, x[j, ])
    r <- growth(w * old(z_surv) + (1 - w) * z[j, ], w * old(g_surv) + (1 - w) * g[j, ], j, 1:2)
    q_next <- min(1, (c(31, 40)[j] - 0.4 * sum(here)) / sum(r * here))
    for (i in 1:2) {
      expect_equal(fit[i, j, ], q * (0.4 + growth(z[i, ], g[i, ], j, 1:2) * q_next))
    }
  }
})

test_that("emigrants placed at random never reach a closed site", {
  set.seed(3) # multinomial destinations
  kernel <- matrix(c(0, 0.5, 0.5, 0.5, 0, 0.5, 0.5, 0.5, 0), 3)
  open <- cbind(c(TRUE, TRUE, FALSE), TRUE)
  imm <- place_emigrants(cbind(c(40, 0, 20), c(0, 30, 0)), kernel, open)
  expect_identical(imm[3, 1], 0L)
  expect_identical(colSums(imm), c(60, 30))
  expect_true(all(imm[c(1, 3), 2] > 0))
})

test_that("habitat selection compares the expected rates without evolution, and with a bank", {
  zero <- matrix(0, 2, 2)
  r <- cbind(c(3, 2), c(4, 5))
  n <- cbind(c(10, 20), c(5, 8))
  at <- cbind(c(0.1, 0.02), c(0.03, 0.2))
  state <- function(ricker, dorm = NULL, bank = NULL) {
    list(alive = 1:2, m = 2, k = 2, step = 1, n_steps = 5, n = n, at = at, lottery = FALSE,
         r_fun = function(step) r, dorm = dorm, bank = bank,
         troph = list(attack = zero, handling = zero, efficiency = zero, dt = 1,
                      consumer = c(FALSE, FALSE), mortality = c(0, 0), ricker = ricker))
  }
  expect_equal(mc_habitat_rates(state(FALSE)), r / (1 + n %*% at))
  expect_equal(mc_habitat_rates(state(TRUE)), r * exp(-n %*% at))
  g <- rep(c(0.5, 0.2), each = 2)
  s <- rep(c(0.9, 0.6), each = 2)
  bank <- cbind(c(4, 0), c(10, 6))
  expect_equal(mc_habitat_rates(state(FALSE, list(g = c(0.5, 0.2), s = c(0.9, 0.6)), bank)),
               g * r / (1 + (g * (n + bank)) %*% at) + (1 - g) * s)
})

test_that("the migrant load adds the shares of immigrants and of seeds, step by step", {
  st <- engine_state(
    m = 2, k = 2, alive = c(1, 3), stay = cbind(c(TRUE, FALSE), c(TRUE, TRUE)),
    imm = cbind(c(2, 9), c(0, 3)), added = cbind(c(1, 9), c(4, 0)),
    n = cbind(c(8, 9), c(10, 12)), start = cbind(c(5, 9), c(16, 7)),
    immigrants = matrix(1:6, 2), load = matrix(0.5, 2, 3))
  mc_migrant_load(st)
  expect_equal(st$immigrants, cbind(c(4, 2), c(3, 4), c(9, 9)))
  expect_equal(st$load, cbind(c(0.5 + 2 / 8 + 1 / 5, 0.5), 0.5, 0.5 + c(4 / 16, 3 / 12)))
})

test_that("the emigration of each site multiplies that of the species, up to 1", {
  st <- engine_state(
    m = 2, k = 2, alive = 1:2, step = 2, ev = NULL, disp_prob_time = NULL, kernels = NULL,
    p_em = rep(c(0.1, 0.4), each = 2), dispersal_site = cbind(c(1, 1), c(0.5, 4)),
    pool_from = NULL, habitat = FALSE, hab_lost = NULL, cf_stay = FALSE,
    troph = list(deterministic = TRUE), n = matrix(100, 2, 2))
  mc_step_emigrate(st)
  expect_equal(st$em, cbind(c(5, 40), c(20, 100)))
})

test_that("each species drifts with its own genetic variance when it recruits", {
  st <- engine_state(
    m = 2, k = 2, alive = 1:2, surv = matrix(0, 2, 2), rec = matrix(5, 2, 2),
    n_new = matrix(5, 2, 2), z_surv = matrix(NA_real_, 2, 2), za = matrix(50, 2, 2),
    frozen = FALSE, extra_v = matrix(0, 2, 2), no_drift = matrix(FALSE, 2, 2),
    e_now = c(50, 50), ev = list(g = c(4, 1), nu = 0.5, ref = 50, b = c(0, 0)))
  set.seed(8) # the drift of the recruits
  mc_recruit_traits(st)
  set.seed(8)
  expect_equal(st$za, 50 + matrix(stats::rnorm(4), 2) * rep(sqrt(c(4, 1) / 2.5), each = 2))
})

test_that("being eaten adds its response to the traits of the survivors", {
  z <- array(50, c(2, 2, 2))
  extra <- array(1:8, c(2, 2, 2))
  st <- engine_state(
    m = 2, k = 2, alive = 1:2, lottery = TRUE, n = matrix(10, 2, 2), r_now = matrix(2, 2, 2),
    mortality = 0.5, pa = z, za = z, frozen = FALSE, e_now = NULL, ev = list(mv = TRUE, q = 2),
    troph = list(deterministic = TRUE),
    trophic_lottery = function(...) list(keep = 1, field = list(), lambda = matrix(20, 2, 2)),
    mv_survive = function(ev, za, surv, n, alive) za,
    trophic_select_mv = function(...) list(extra = extra))
  mc_step_reproduce(st)
  expect_equal(st$z_surv, z + extra)
})

test_that("a site can have a single microsite, but not less", {
  expect_equal(as.numeric(mc_lottery_microsites(1, 3)), rep(1, 3))
  expect_error(mc_lottery_microsites(c(1, 0.5, 2), 3), "microsites")
  expect_error(mc_lottery_microsites(c(1, NA, 2), 3), "microsites")
  expect_error(mc_lottery_microsites("2", 3), "microsites")
  expect_error(mc_check_mortality(NA_real_), "mortality")
  expect_error(mc_check_mortality(c(0.1, 0.2)), "mortality")
})

test_that("with several steps per generation, a step has that fraction of the evolution", {
  ga <- cbind(c(4, 5), c(3, 2))
  za <- cbind(c(46, 45), c(44, 50))
  n <- cbind(c(20, 30), c(24, 40))
  ev <- list(dyn = TRUE, per = 4, nu = 0.5, vm = c(0.1, 0.2), vsel = TRUE, ref = 50,
             b = c(0, 0), sigma = c(6, 8), ve = c(1, 3), sexual = FALSE)
  st <- engine_state(
    m = 2, k = 2, alive = 1:2, lottery = FALSE, frozen = FALSE, troph_fed = NULL, n = n,
    za = za, pa = za, ga = ga, vg = ga, e_now = c(53, 47), ev = ev)
  set.seed(9) # the drift of the means
  mc_step_select(st)
  set.seed(9)
  width <- ga + rep(c(37, 67), each = 2)
  expect_equal(st$za, za + ga / width * (c(53, 47) - za) / 4 +
                 matrix(stats::rnorm(4), 2) * sqrt(ga / (4 * 0.5 * n)))
  expect_equal(st$ga, ga * (1 - 1 / (2 * 0.5 * n))^(1 / 4) +
                 (rep(c(0.1, 0.2), each = 2) - ga^2 / width) / 4)
})

test_that("settlers are filtered with the variance of their own species", {
  em <- cbind(c(10, 4), c(6, 8))
  kernel <- matrix(c(0, 1, 1, 0), 2)
  z <- cbind(c(46, 45), c(44, 50))
  st <- engine_state(
    m = 2, k = 2, alive = 1:2, em_to = em, za = z, pa = z, e_now = c(53, 47),
    flow_matrix = kernel, surv_d = c(0.5, 0.8),
    ev = list(g = c(4, 1), sigma = c(6, 8), ve = c(1, 3)))
  mc_habitat_filter(st)
  width <- rep(c(41, 68), each = 2)
  expect_equal(st$imm, em[2:1, ] * exp(-(z[2:1, ] - c(53, 47))^2 / (2 * width)) *
                 rep(c(0.5, 0.8), each = 2))
})

test_that("a change of environment at the second step counts", {
  env <- function(step) c(1, 2 + (step >= 2))
  out <- since_change(env, 4, c(1, 2, 4), c("s1", "s2"))
  expect_equal(out$end, c(s1 = 4L, s2 = 2L))
  expect_equal(unname(out$history), rbind(c(1L, 2L, 4L), c(1L, 0L, 2L)))
})

test_that("a row of the dispersal matrix cannot sum to more than 1, however little", {
  run <- function(kernel) {
    mc_dynamics(matrix(2, 2, 2), diag(0.05, 2), 0.1, n_steps = 2, seed_steps = 1,
                disp_matrix = kernel)
  }
  expect_error(run(matrix(c(0, 0.4, 1.1, 0), 2)), "disp_matrix")
  expect_error(run(matrix(c(0, 0.4, 1.0001, 0), 2)), "disp_matrix")
  expect_no_error(run(matrix(c(0, 0.4, 1, 0), 2)))
})

test_that("a single immigrant into a resident population adds to the load", {
  one <- function(imm, added) {
    st <- engine_state(
      m = 1, k = 1, alive = 1, step = 5, n = matrix(10), start = matrix(8), lottery = FALSE,
      imm = matrix(imm), added = matrix(added), present = matrix(TRUE), arrival = matrix(2L),
      propagule = matrix(3L), immigrants = matrix(0), load = matrix(0))
    mc_step_colonisation(st)
    c(st$immigrants, st$load)
  }
  expect_equal(one(1, 0), c(1, 1 / 10))
  expect_equal(one(0, 1), c(1, 1 / 8))
  expect_equal(one(0, 0), c(0, 0))
})

test_that("a species with one dormant seed left is not dropped", {
  st <- engine_state(
    m = 1, k = 3, alive = 1:3, step = 5, last_seed = 1, n = matrix(c(4, 0, 0), 1),
    bank = matrix(c(0, 1, 0), 1), at = diag(3), dispersal = rep(0.1, 3),
    extirpation = rep(0, 3), inside = NULL)
  mc_step_prune(st)
  expect_equal(st$alive, 1:2)
  expect_equal(st$bank, matrix(c(0, 1), 1))
})

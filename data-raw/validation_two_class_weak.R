# Why does `immigrant_selection = "two_class"` fall short of the individual engine under weak
# selection? Item 00 (iv) of the roadmap. All data are simulated; no simulation is run here:
# the individual-engine values are those of criterion T3 of data-raw/validation_two_class.R
# (data-raw/validation_two_class.rds), and the rest are deterministic recursions.
#
# Background. In cell 1 of data-raw/validation_two_class.R (weak selection, K = G / W = 0.05,
# m = 0.05, optima D = 2 apart, W = sigma^2 + P = 1), the two-class recursion, and the engine
# with "two_class", gave a divergence of 1.17 where the individual engine (selection on
# fecundity, sexual inheritance) gave 1.46, 20% more; in cells 2 to 5 they agreed within 3%.
# The two-class model merges the offspring of immigrants with the residents after one round of
# selection. The hypothesis (not tested) is that in the individual engine the descendants of
# immigrants stay distinct, and selected against, for more than one generation, because an
# offspring of an immigrant and a resident carries half the immigrant deviation, a grandchild a
# quarter, and so on, and under weak selection these lineages are slow to be purged.
#
# Two recursions, both without drift (the limit of large populations):
#   (a) Distribution recursion, the continuum limit of the individual engine: the density of
#       breeding values in each site on a grid; adults after dispersal are weighted by their
#       mean fitness exp(-(a - theta)^2 / (2 (sigma^2 + E))) as mothers and as fathers;
#       offspring take the midparent value plus a segregation deviation from N(0, G / 2), as
#       in simulate_individuals(); a share m of the offspring of each site disperses to the
#       other. The divergence is the difference of the mean breeding values after dispersal.
#   (b) Classes by generation since arrival, J classes: immigrants (class 0), their maternal
#       descendants after 1, ..., J - 1 generations, and residents (class J, which absorbs the
#       older ones). Each class has variance G and is selected as in the two-class model
#       (weight n_c w_c with w_c = exp(-d_c^2 / 2), shift K d_c); the offspring of a mother of
#       class c go to class c + 1 (J stays J) with mean (a_c* + abar*) / 2, the father being
#       drawn from the whole selected population (mean abar*). J = 1 is the two-class model.
#
# Criteria, fixed and committed before computing anything (2026-12-07):
#   W0. Check of (b): with J = 1, the divergence equals that of recursion_1() of
#       data-raw/validation_two_class.R within 1e-8 in the five cells.
#   W1. The distribution recursion (a) is within 5% of the individual engine (T3) in all five
#       cells, cell 1 included. If W1 holds, the shortfall in cell 1 is a matter of the shape
#       of the distribution and of the lineages, not of drift or finite populations.
#   W2. Classes by generation since arrival (b): some J <= 3 is within 5% of the individual
#       engine in cell 1 while staying within 5% in cells 2 to 5. Reported for J = 1 to 8 and
#       J = 30. If W2 holds, an option with a few classes is worth implementing; if it fails,
#       the persistence of lineages as a few discrete classes does not explain the gap.
#   W3. `steps_per_generation` (the second question of item 00 (iv)). With g steps per
#       generation, the engine selects and merges the classes in every step, with response
#       K d / g but the full fitness weights w_c. The alternative divides them, w_c^(1 / g), so
#       that a generation accumulates w_c. Both versions of the two-class recursion are
#       computed for g = 1, 2 and 4 with dispersal per step 1 - (1 - m)^(1 / g), in the five
#       cells. The decision is taken for the version whose divergence at g = 2 and 4 stays
#       within 5% of that at g = 1 in all cells; if both or neither do, the code stays as it
#       is and the result is reported.
# Everything is reported, failures included.
#
# Post hoc analysis, added after W0 to W3 were computed (2026-12-07), declared as such. W2
# failed: the classes close only part of the gap in cell 1 (1.17 to 1.31 of 1.46), while the
# distribution recursion (W1) matched the individual engine and showed a within-site genetic
# variance well above G (0.19 against G = 0.05 in cell 1). P1 asks whether that variance
# accounts for the rest: the two-class recursion with G replaced by the within-site variance V
# of site 1 from W1 (K = V / (sigma^2 + E + V) and fitness width sigma^2 + E + V), in the five
# cells. No criterion; reported as a diagnostic.
#
# Run from the root of the package: Rscript data-raw/validation_two_class_weak.R
# The results are saved in data-raw/validation_two_class_weak.rds.

# Settings ----
out_file <- "data-raw/validation_two_class_weak.rds"
grid_step <- 0.01  # step of the grid of breeding values in (a)
grid_half <- 8     # the grid spans -8 to 8
max_gen <- 20000   # generations to convergence
tol <- 1e-12       # convergence of the divergence between generations
J_values <- c(1:8, 30)
g_values <- c(1, 2, 4)

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}

cells <- data.frame(K = c(0.05, 0.2, 0.05, 0.5, 0.2), m = c(0.05, 0.1, 0.01, 0.2, 0.05),
                    D = c(2, 2, 4, 4, 4))
cell_par <- function(r) {
  K <- cells$K[r]
  G <- K
  E <- min(K, 0.2)
  list(K = K, m = cells$m[r], D = cells$D[r], G = G, E = E, s2 = 1 - G - E)
}

# (a) distribution recursion
distribution_recursion <- function(p) {
  x <- seq(-grid_half, grid_half, by = grid_step)
  n <- length(x)
  h <- grid_step
  theta <- c(p$D / 2, -p$D / 2)
  w <- lapply(theta, function(t) exp(-(x - t)^2 / (2 * (p$s2 + p$E))))
  # segregation kernel N(0, G / 2) on the grid
  ks <- seq(-ceiling(6 * sqrt(p$G / 2) / h), ceiling(6 * sqrt(p$G / 2) / h)) * h
  kern <- stats::dnorm(ks, 0, sqrt(p$G / 2))
  kern <- kern / sum(kern)
  conv_same <- function(f, k) {
    full <- stats::convolve(f, rev(k), type = "open")
    off <- (length(k) - 1) / 2
    full[off + seq_len(length(f))]
  }
  u <- lapply(theta, function(t) stats::dnorm(x, t, sqrt(p$G)) * h)  # masses on the grid
  div_old <- Inf
  for (i in seq_len(max_gen)) {
    off <- lapply(1:2, function(s) {
      f <- u[[s]] * w[[s]]
      f <- f / sum(f)
      # midparent: sum of two independent draws, halved; the sum lives on the grid of
      # 2 x, whose even points fall on the grid of x after halving
      s2 <- stats::convolve(f, rev(f), type = "open")  # index k: x_1 + x_1 + (k - 1) h
      mid <- s2[seq(1, length(s2), by = 2)]            # midpoints x_1 + (j - 1) h
      # the midpoints span the grid of x exactly: (x_1 + x_1) / 2 to (x_n + x_n) / 2
      mid <- pmax(mid, 0)
      mid <- conv_same(mid / sum(mid), kern)
      pmax(mid, 0) / sum(pmax(mid, 0))
    })
    u <- list((1 - p$m) * off[[1]] + p$m * off[[2]], (1 - p$m) * off[[2]] + p$m * off[[1]])
    div <- sum(u[[1]] * x) - sum(u[[2]] * x)
    if (abs(div - div_old) < tol) break
    div_old <- div
  }
  c(divergence = div, generations = i,
    var_site1 = sum(u[[1]] * x^2) - sum(u[[1]] * x)^2)
}

# (b) classes by generation since arrival; J = 1 is the two-class model. With g steps per
# generation (W3, J = 1 only): response K d / g, dispersal per step 1 - (1 - m)^(1 / g), and
# fitness weights w or w^(1 / g)
class_recursion <- function(p, J, g = 1, divide = FALSE) {
  theta <- c(p$D / 2, -p$D / 2)
  m <- 1 - (1 - p$m)^(1 / g)
  K <- p$K / g
  # offspring (before dispersal) of each site: weights and means of classes 1..J
  # (class 0 is made by dispersal)
  wt <- list(c(rep(0, J - 1), 1), c(rep(0, J - 1), 1))
  mu <- list(rep(theta[1], J), rep(theta[2], J))
  div_old <- Inf
  for (i in seq_len(max_gen * g)) {
    pooled <- vapply(1:2, function(s) sum(wt[[s]] * mu[[s]]), 0)
    new_wt <- wt
    new_mu <- mu
    div <- 0
    for (s in 1:2) {
      o <- 3 - s
      # after dispersal: class 0 immigrants (pooled offspring of the other site), classes
      # 1..J local
      n_c <- c(m, (1 - m) * wt[[s]])
      a_c <- c(pooled[o], mu[[s]])
      div <- div + (if (s == 1) 1 else -1) * sum(n_c * a_c)
      d <- theta[s] - a_c
      w_c <- exp(-d^2 / 2)
      if (divide) w_c <- w_c^(1 / g)
      sel <- n_c * w_c
      sel <- sel / sum(sel)
      a_star <- a_c + K * d
      a_bar <- sum(sel * a_star)
      # offspring of mothers of class c (0..J) go to class min(c + 1, J)
      to <- pmin(seq_along(sel), J)
      nw <- tapply(sel, factor(to, levels = seq_len(J)), sum)
      nw[is.na(nw)] <- 0
      nm <- tapply(sel * (a_star + a_bar) / 2, factor(to, levels = seq_len(J)), sum)
      nm[is.na(nm)] <- 0
      new_wt[[s]] <- as.numeric(nw)
      new_mu[[s]] <- ifelse(nw > 0, as.numeric(nm) / pmax(as.numeric(nw), 1e-300), theta[s])
    }
    wt <- new_wt
    mu <- new_mu
    if (abs(div - div_old) < tol) break
    div_old <- div
  }
  div
}

if (sys.nframe() == 0) {
  t0 <- Sys.time()
  t3 <- readRDS("data-raw/validation_two_class.rds")$one_trait
  source("data-raw/validation_two_class.R", local = (tc <- new.env()))

  stamp("W0")
  w0 <- data.frame(cell = 1:5, recursion_1 = vapply(1:5, function(r) {
    p <- cell_par(r)
    tc$recursion_1(p$K, p$m, p$D)
  }, 0), J1 = vapply(1:5, function(r) class_recursion(cell_par(r), 1), 0))
  w0$diff <- abs(w0$J1 - w0$recursion_1)
  w0$pass <- w0$diff <= 1e-8
  print(w0, digits = 6)

  stamp("W1")
  w1 <- do.call(rbind, lapply(1:5, function(r) {
    d <- distribution_recursion(cell_par(r))
    data.frame(cell = r, distribution = d[["divergence"]], generations = d[["generations"]],
               var_site1 = d[["var_site1"]], ibm = t3$ibm[r], ibm_se = t3$ibm_se[r],
               two_class = w0$J1[r], rel = d[["divergence"]] / t3$ibm[r] - 1,
               pass = abs(d[["divergence"]] / t3$ibm[r] - 1) <= 0.05)
  }))
  print(w1, digits = 4)

  stamp("W2")
  w2 <- do.call(rbind, lapply(J_values, function(J) {
    got <- vapply(1:5, function(r) class_recursion(cell_par(r), J), 0)
    data.frame(J = J, cell = 1:5, divergence = got, ibm = t3$ibm, rel = got / t3$ibm - 1,
               within = abs(got / t3$ibm - 1) <= 0.05)
  }))
  print(w2, digits = 4)
  ok_J <- vapply(J_values, function(J) all(w2$within[w2$J == J]), TRUE)
  w2_pass <- any(ok_J & J_values <= 3)

  stamp("W3")
  w3 <- do.call(rbind, lapply(1:5, function(r) {
    p <- cell_par(r)
    do.call(rbind, lapply(c(FALSE, TRUE), function(dv) {
      got <- vapply(g_values, function(g) class_recursion(p, 1, g, dv), 0)
      data.frame(cell = r, weights = if (dv) "divided" else "full", g = g_values,
                 divergence = got, rel_to_g1 = got / got[1] - 1)
    }))
  }))
  print(w3, digits = 4)
  stable <- vapply(c("full", "divided"), function(v) {
    all(abs(w3$rel_to_g1[w3$weights == v]) <= 0.05)
  }, TRUE)
  w3_decision <- if (sum(stable) == 1) names(stable)[stable] else "unchanged"

  stamp("P1 (post hoc)")
  p1 <- do.call(rbind, lapply(1:5, function(r) {
    p <- cell_par(r)
    V <- w1$var_site1[r]
    width <- p$s2 + p$E + V
    # rescale to width 1 so that recursion_1() applies: distances in units of sqrt(width)
    got <- tc$recursion_1(V / width, p$m, p$D / sqrt(width)) * sqrt(width)
    data.frame(cell = r, G = p$G, V = V, two_class_V = got, ibm = t3$ibm[r],
               rel = got / t3$ibm[r] - 1)
  }))
  print(p1, digits = 4)

  pass <- c(W0 = all(w0$pass), W1 = all(w1$pass), W2 = w2_pass)
  saveRDS(list(w0 = w0, w1 = w1, w2 = w2, w2_ok_J = setNames(ok_J, J_values), w3 = w3,
               w3_stable = stable, w3_decision = w3_decision, p1 = p1, pass = pass,
               elapsed_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
          out_file)
  stamp(paste(names(pass), pass, collapse = ", "), "; W3 decision: ", w3_decision)
}

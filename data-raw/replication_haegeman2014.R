# Replication of the consumer-resource metacommunity model of Haegeman & Loreau (2014, Ecology
# Letters 17: 175-184, doi:10.1111/ele.12214), item (i) of block I of dev/ROADMAP.md: the reference
# for the multi-trophic engine. Model (1) of the paper, for consumer i and resource in patch k:
#   dN_ik/dt = e c_ik R_k N_ik - m N_ik + alpha (<N_i> - N_ik)
#   dR_k/dt  = g_k(R_k) - sum_i c_ik R_k N_ik + beta (<R> - R_k),
# with <.> the mean over patches, alpha the dispersal of consumers, beta that of the resource and
# g_k(R) = b R (B_k - R) for a biotic resource. Two patches, the parameters of their Fig. 2:
# e = m = b = 1; S1 (c = 3.0, 0), S2 (0, 2.6), G (1.8, 1.6); (a) and (c) B = (1, 1), (b) and (d)
# B = (0.6, 1.4); (a) and (b) without G. Equilibria are found by integrating the ODE with deSolve
# (GPL, used here only) over a grid of alpha in 10^-3 to 10^3 and beta in 10^-2 to 10^3, as in
# their figure, and checked by the size of the derivatives at the end.
# Criterion set before running, from the text and Fig. 2 of the paper (biomass of a species as
# its sum over the two patches; "dominant" means more than 95% of total consumer biomass):
#   I   (alpha = beta = 10^-3, 10^-2):  in (a) and (c), S1 and S2 both above 0.075, Shannon local
#       diversity below regional; G absent in (c);
#   III (alpha = 10^-3, beta = 10^3):   S1 dominant in all four panels;
#   IV  (alpha = beta = 10^3):          S1 dominant in (a) and (b), G dominant in (c) and (d);
#   II  (alpha = 10^3, beta = 10^-2):   in (b) S1 absent and S2 above 0.375; in (c) G dominant;
#       in (d) S2 and G both above 0.075;
#   and in (c), S1 and S2 absent (below 10^-4) at every beta for alpha >= 10.
# Run from the root of the package: Rscript data-raw/replication_haegeman2014.R. N_ALPHA,
# N_BETA, CORES and OUTPUT change the run.
n_alpha <- as.integer(Sys.getenv("N_ALPHA", "61"))
n_beta <- as.integer(Sys.getenv("N_BETA", "51"))
cores <- as.integer(Sys.getenv("CORES", "8"))
output <- Sys.getenv("OUTPUT", "data-raw/replication_haegeman2014.rds")

hl_panels <- list(
  a = list(c = rbind(S1 = c(3.0, 0), S2 = c(0, 2.6)), B = c(1, 1)),
  b = list(c = rbind(S1 = c(3.0, 0), S2 = c(0, 2.6)), B = c(0.6, 1.4)),
  c = list(c = rbind(S1 = c(3.0, 0), S2 = c(0, 2.6), G = c(1.8, 1.6)), B = c(1, 1)),
  d = list(c = rbind(S1 = c(3.0, 0), S2 = c(0, 2.6), G = c(1.8, 1.6)), B = c(0.6, 1.4))
)

# right-hand side of model (1); state: N (species x patches, by column) then R (patches)
hl_rhs <- function(t, y, p) {
  s <- nrow(p$c)
  m <- ncol(p$c)
  n <- matrix(y[seq_len(s * m)], s, m)
  r <- y[s * m + seq_len(m)]
  dn <- p$e * p$c * n * rep(r, each = s) - p$m * n + p$alpha * (rowMeans(n) - n)
  dr <- p$b * r * (p$B - r) - colSums(p$c * n) * r + p$beta * (mean(r) - r)
  list(c(dn, dr))
}

hl_equilibrium <- function(panel, alpha, beta, e = 1, m = 1, b = 1) {
  p <- c(panel, list(alpha = alpha, beta = beta, e = e, m = m, b = b))
  s <- nrow(p$c)
  y <- c(rep(0.1, s * ncol(p$c)), p$B)
  horizon <- 2e3
  for (attempt in 1:6) {
    out <- deSolve::lsoda(y, c(0, horizon), hl_rhs, p, rtol = 1e-10, atol = 1e-12)
    y <- pmax(out[nrow(out), -1], 0)
    residual <- max(abs(hl_rhs(0, y, p)[[1]]))
    if (residual < 1e-9) break
    horizon <- horizon * 4
  }
  n <- matrix(y[seq_len(s * ncol(p$c))], s, dimnames = list(rownames(p$c), NULL))
  list(n = n, r = y[s * ncol(p$c) + seq_along(p$B)], residual = residual)
}

shannon <- function(x) {
  x <- x[x > 0]
  if (!length(x)) return(0)
  q <- x / sum(x)
  -sum(q * log(q))
}
# Appendix S3: local diversity is the biomass-weighted mean of patch Shannon diversities,
# regional diversity the Shannon diversity of the regional biomasses
hl_diversity <- function(n) {
  w <- colSums(n) / sum(n)
  c(local = sum(w * apply(n, 2, shannon)), regional = shannon(rowSums(n)))
}

hl_grid <- function(alpha, beta) {
  grid <- expand.grid(panel = names(hl_panels), alpha = alpha, beta = beta,
                      stringsAsFactors = FALSE)
  rows <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i, ]
    eq <- hl_equilibrium(hl_panels[[g$panel]], g$alpha, g$beta)
    total <- rowSums(eq$n)
    d <- hl_diversity(eq$n)
    data.frame(panel = g$panel, alpha = g$alpha, beta = g$beta,
               species = names(total), biomass = unname(total),
               patch1 = eq$n[, 1], patch2 = eq$n[, 2], local = d[["local"]],
               regional = d[["regional"]], residual = eq$residual)
  }, mc.cores = cores)
  do.call(rbind, rows)
}

hl_criteria <- function(lim) {
  at <- function(panel, alpha, beta) {
    d <- lim[lim$panel == panel & lim$alpha == alpha & lim$beta == beta, ]
    stats::setNames(d$biomass, d$species)
  }
  share <- function(x, sp) x[[sp]] / sum(x)
  div <- function(panel, alpha, beta) {
    lim[lim$panel == panel & lim$alpha == alpha & lim$beta == beta, c("local", "regional")][1, ]
  }
  I_a <- at("a", 1e-3, 1e-2)
  I_c <- at("c", 1e-3, 1e-2)
  c(
    I_coexist = all(I_a[c("S1", "S2")] > 0.075) && all(I_c[c("S1", "S2")] > 0.075),
    I_local_below_regional = with(div("a", 1e-3, 1e-2), local < regional) &&
      with(div("c", 1e-3, 1e-2), local < regional),
    I_no_G = I_c[["G"]] < 1e-4,
    III_S1 = all(vapply(names(hl_panels), function(p) share(at(p, 1e-3, 1e3), "S1") > 0.95,
                        logical(1))),
    IV_S1 = share(at("a", 1e3, 1e3), "S1") > 0.95 && share(at("b", 1e3, 1e3), "S1") > 0.95,
    IV_G = share(at("c", 1e3, 1e3), "G") > 0.95 && share(at("d", 1e3, 1e3), "G") > 0.95,
    II_b = at("b", 1e3, 1e-2)[["S1"]] < 1e-4 && at("b", 1e3, 1e-2)[["S2"]] > 0.375,
    II_c = share(at("c", 1e3, 1e-2), "G") > 0.95,
    II_d = all(at("d", 1e3, 1e-2)[c("S2", "G")] > 0.075)
  )
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  limits <- hl_grid(c(1e-3, 1e3), c(1e-2, 1e3))
  alpha <- 10^seq(-3, 3, length.out = n_alpha)
  beta <- 10^seq(-2, 3, length.out = n_beta)
  grid <- hl_grid(alpha, beta)
  criteria <- hl_criteria(limits)
  c_large <- grid[grid$panel == "c" & grid$alpha >= 10 & grid$species %in% c("S1", "S2"), ]
  criteria["c_specialists_out"] <- all(c_large$biomass < 1e-4)
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  saveRDS(list(grid = grid, limits = limits, criteria = criteria, panels = hl_panels,
               max_residual = max(grid$residual, limits$residual), minutes = minutes,
               date = Sys.Date()), output, compress = "xz")
  print(limits[, c("panel", "alpha", "beta", "species", "biomass", "local", "regional")],
        digits = 3, row.names = FALSE)
  print(criteria)
  cat("largest derivative at the end:", max(grid$residual, limits$residual), "\n")
  cat(round(minutes, 1), "min\n")
}

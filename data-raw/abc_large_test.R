# Post hoc check of data-raw/abc_internal.R and data-raw/abc_visits.R with 2000 test cases instead
# of 200. The R2 of lambda with 200 cases depends on the draw of the cases (0.40 to 0.60 in random
# subsets of 200), across the criterion of 0.5, so the two studies are scored again on the last
# 2000 simulations of their own tables, left out of the training (18 200 simulations remain; the
# fit that ignores detection keeps the 50 000 of abc_recovery.rds). `lo` and `hi` are the 95%
# interval of the R2 by bootstrap of the test cases, for one fitted forest; `lo200` and `hi200`
# are the 95% range of the R2 in subsets of 200 cases. The criteria are those of the two scripts.
# The table of abc_visits.R is not versioned: run that script with TABLE set to a path and give
# the same TABLE here. One job per process, in parallel:
#   TABLE=<path> Rscript data-raw/abc_large_test.R internal | modelled | ignored
# Each job writes its scores to data-raw/abc_large_test_<job>.rds.
# RUN LOG 2026-12-29 America/Campo_Grande: internal 9 min, modelled 29 min, ignored 51 min, with
# 5 cores each. See dev/ROADMAP.md, item 2zzzm.
suppressMessages(devtools::load_all(".", quiet = TRUE)); options(comdynamite.cite = FALSE, width = 150)
job <- commandArgs(TRUE)[1]; cores <- 5; n_test <- 2000
score <- function(fit, pseudo, pars, prior, label) {
  pseudo <- pseudo[rowSums(!is.finite(as.matrix(pseudo[fit$statistics]))) == 0, ]
  est <- do.call(rbind, lapply(split(seq_len(nrow(pseudo)), ceiling(seq_len(nrow(pseudo)) / 500)), function(i) {
    e <- predict(fit, pseudo[i, ], cores = cores); e <- do.call(rbind, lapply(pars, function(p) {
      x <- e[e$parameter == p, ]; x$truth <- pseudo[[p]][i]; x$row <- i; x})); e }))
  do.call(rbind, lapply(pars, function(p) { x <- est[est$parameter == p, ]
    r2 <- function(k) 1 - sum((x$truth[k] - x$estimate[k])^2) / sum((x$truth[k] - mean(x$truth[k]))^2)
    set.seed(1); b <- replicate(1000, r2(sample.int(nrow(x), replace = TRUE))); s <- replicate(1000, r2(sample.int(nrow(x), 200)))
    data.frame(fit = label, parameter = p, n = nrow(x), r2 = r2(seq_len(nrow(x))), lo = quantile(b, .025), hi = quantile(b, .975),
      lo200 = quantile(s, .025), hi200 = quantile(s, .975), coverage = mean(x$truth >= x$low & x$truth <= x$high),
      bias = mean(x$estimate - x$truth) / diff(prior[[p]]), row.names = NULL) }))
}
if (job == "internal") {
  t <- readRDS("data-raw/abc_internal.rds")$table; st <- attr(t, "statistics"); prior <- attr(t, "prior")
  test <- seq_len(nrow(t)) > nrow(t) - n_test
  tr <- t[!test, ]; attributes(tr)[c("prior", "parameters", "statistics")] <- attributes(t)[c("prior", "parameters", "statistics")]
  pseudo <- as.data.frame(t)[test, ]; pseudo <- pseudo[rowSums(!is.finite(as.matrix(pseudo))) == 0, ]
  out <- rbind(score(abc_fit(tr, statistics = st[!startsWith(st, "int_")], cores = cores), pseudo, names(prior), prior, "global"),
               score(abc_fit(tr, statistics = st, cores = cores), pseudo, names(prior), prior, "global + internal"))
} else {
  t <- readRDS(Sys.getenv("TABLE")); prior <- attr(t, "prior"); test <- seq_len(nrow(t)) > nrow(t) - n_test
  table_of <- function(v) { pre <- paste0("v", v, "__"); cl <- attr(t, "statistics")[startsWith(attr(t, "statistics"), pre)]
    o <- as.data.frame(t)[c(names(prior), cl)]; names(o) <- sub(pre, "", names(o), fixed = TRUE); o }
  if (job == "ignored") fp <- abc_fit(readRDS("data-raw/abc_recovery.rds")$table, cores = cores)
  out <- do.call(rbind, lapply(c(1, 2, 3, 5, 7, 10), function(v) { d <- table_of(v)
    if (job == "ignored") return(cbind(visits = v, score(fp, d[test, ], setdiff(names(prior), "log_detection"), prior, job)))
    tr <- d[!test, ]; attr(tr, "prior") <- prior; attr(tr, "parameters") <- names(prior); attr(tr, "statistics") <- setdiff(names(d), names(prior)); class(tr) <- class(t)
    cbind(visits = v, score(abc_fit(tr, cores = cores), d[test, ], names(prior), prior, job)) }))
}
saveRDS(out, paste0("data-raw/abc_large_test_", job, ".rds")); print(out[order(out$parameter), ], digits = 3, row.names = FALSE)

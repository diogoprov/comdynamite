# Package A, monopolization: analysis of the runs of mono_run.R against the criteria fixed in
# dev/plano-pacote-monopolizacao.md. The community is the unit: contrasts are paired within it,
# and intervals are bootstraps of communities.
#
#   Rscript data-raw/mono_analysis.R            all the studies that have finished
#   STUDY=q16,q30 Rscript data-raw/mono_analysis.R
#   PILOT=1 ... reads the pilots: ONLY the validity checks are printed, not the hypotheses
suppressMessages({
  library(dplyr)
  library(tidyr)
})

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
studies <- strsplit(Sys.getenv("STUDY", "sens,q16,q13,q30,q07"), ",")[[1]]
root <- Sys.getenv("JOBS", "data-raw/mono_jobs")
cores <- as.integer(Sys.getenv("CORES", "8"))
n_boot <- 2000
min_effect <- 0.05
set.seed(20261230)                    # bootstrap and split of question 7

read_study <- function(study) {
  dir <- file.path(root, paste0(study, if (pilot) "_pilot" else ""))
  files <- list.files(dir, "^job_.*rds$", full.names = TRUE)
  if (length(files) == 0) return(NULL)
  x <- bind_rows(parallel::mclapply(files, readRDS, mc.cores = cores))
  if (study == "q07") return(x)
  left_join(x, readRDS(file.path(dir, "cells.rds")), by = "cell")
}

# Mean and 95% interval of a value per community ----
boot_ci <- function(v) {
  v <- v[!is.na(v)]
  if (length(v) < 2) return(tibble(mean = mean(v), low = NA, high = NA, n = length(v)))
  b <- colMeans(matrix(sample(v, length(v) * n_boot, TRUE), length(v)))
  q <- stats::quantile(b, c(0.025, 0.975), names = FALSE)
  tibble(mean = mean(v), low = q[1], high = q[2], n = length(v))
}
ci_by <- function(x, value, ...) {
  x |>
    group_by(...) |>
    reframe(boot_ci({{ value }}))
}
met <- function(d, sign = 1) sign * d$mean >= min_effect & (if (sign > 0) d$low > 0 else d$high < 0)
show <- function(title, x) {
  cat("\n##", title, "\n")
  print(as.data.frame(mutate(x, across(where(is.numeric), \(v) signif(v, 3)))), row.names = FALSE)
}
# value of each community in each cell, M and the secondary measures
per_community <- function(x, ...) {
  x |>
    group_by(community, ...) |>
    summarise(m = mean(monopolized), open = mean(open), sorted = mean(sorted),
              empty = mean(size == 0), alpha = mean(richness), gamma = first(gamma),
              dominants = n_distinct(dominant[size > 0]), lag = mean(lag, na.rm = TRUE),
              .groups = "drop")
}
result <- list()

# V2: M close to 0 without evolution, in every cell ----
check_v2 <- function(x, study) {
  v <- x |>
    filter(h2 == 0) |>
    group_by(cell) |>
    summarise(m = mean(monopolized))
  cat("\nV2", study, ": largest M without evolution =", round(max(v$m), 3),
      if (max(v$m) <= 0.03) "PASS" else "FAIL", "\n")
  max(v$m)
}

for (study in studies) {
  x <- read_study(study)
  if (is.null(x)) next
  cat("\n====", study, if (pilot) "(pilot: validity only)", "====\n")
  if (study != "q07") {
    result[[study]]$v2 <- check_v2(x, study)
    cat("empty sites:", round(mean(x$size == 0), 4), " NA in the index:",
        sum(is.na(x$igr) & x$size > 0), "\n")
  } else {
    cat("communities per model:", table(x$model), "\nNA per statistic:\n")
    print(colSums(is.na(x))[colSums(is.na(x)) > 0])
  }
  if (pilot) next

  # Sensitivity, V3 and V4 ----
  if (study == "sens") {
    p <- x |>
      group_by(community, change, h2) |>
      summarise(m = mean(monopolized), head = mean(monopolized[headwater]) -
                  mean(monopolized[!headwater]), .groups = "drop")
    tab <- p |>
      pivot_longer(c(m, head)) |>
      ci_by(value, name, h2, change)
    v3 <- p |>
      filter(change %in% c("base", "steps3000"), h2 > 0) |>
      select(-head) |>
      pivot_wider(names_from = change, values_from = m) |>
      mutate(d = steps3000 - base) |>
      ci_by(d, h2)
    show("V4 M and headwater difference by change of setting", tab)
    show("V3 change in M from step 1000 to 3000 (below 0.05 in absolute value)", v3)
    result$sens <- c(result$sens, list(table = tab, v3 = v3))
  }

  # Question 16 ----
  if (study == "q16") {
    p <- x |>
      group_by(community, landscape, dispersal, h2) |>
      summarise(m = mean(monopolized), m_open = mean(open),
                head = mean(monopolized[headwater]) - mean(monopolized[!headwater]),
                .groups = "drop")
    diff <- ci_by(filter(p, h2 > 0), head, landscape, dispersal, h2)
    a <- filter(diff, landscape == "river")
    k <- sum(met(a))
    control <- filter(diff, landscape == "implicit")
    cat("\ncontrol (implicit), largest difference:", round(max(abs(control$mean)), 3),
        if (all(abs(control$mean) < 0.03)) "PASS" else "FAIL: nothing can be concluded", "\n")
    show("H16a headwaters minus the rest", diff)
    cat("H16a:", if (k >= 4) "YES" else if (k >= 2) "DEPENDS" else "NO", "(", k, "of 6 )\n")
    vs <- p |>
      filter(h2 > 0, landscape != "implicit") |>
      select(community, landscape, dispersal, h2, head) |>
      pivot_wider(names_from = landscape, values_from = head) |>
      mutate(long = long - river, drift = drift - river, overland = overland - river) |>
      pivot_longer(c(long, drift, overland), names_to = "contrast") |>
      ci_by(value, contrast, dispersal, h2)
    show("H16b (long), H16c (drift, > 0), H16d (overland, < 0): change of the difference", vs)
    m_all <- ci_by(p, m, landscape, dispersal, h2)
    show("M", filter(m_all, h2 > 0))
    # mechanism: monopolized or not against log immigrants, within each community
    slope <- x |>
      filter(h2 > 0, landscape == "river", size > 0, immigrants > 0) |>
      group_by(community, dispersal, h2) |>
      filter(sum(monopolized) > 2, sum(!monopolized) > 2) |>
      summarise(slope = stats::cov(log10(immigrants), monopolized) /
                  stats::var(log10(immigrants)), .groups = "drop") |>
      ci_by(slope, dispersal, h2)
    show("Change in M per tenfold more immigrants", slope)
    result$q16 <- c(result$q16, list(diff = diff, contrasts = vs, m = m_all, slope = slope))
  }

  # Question 13 ----
  if (study == "q13") {
    p <- per_community(x, scenario, bank, dispersal, h2)
    regional <- ci_by(p, dominants, scenario, bank, dispersal, h2)
    wide <- p |>
      filter(h2 > 0) |>
      select(community, scenario, bank, dispersal, h2, m) |>
      pivot_wider(names_from = bank, values_from = m)
    contrast <- bind_rows(lapply(c("0.5", "0.2"), function(g) {
      wide |>
        transmute(community, scenario, dispersal, h2, germination = as.numeric(g),
                  bank_none = .data[[paste0("bank", g)]] - none,
                  bank_control = .data[[paste0("bank", g)]] - .data[[paste0("control", g)]],
                  control_none = .data[[paste0("control", g)]] - none)
    })) |>
      pivot_longer(c(bank_none, bank_control, control_none), names_to = "contrast") |>
      ci_by(value, contrast, scenario, germination, dispersal, h2)
    show("Contrasts of M", contrast)
    verdict <- contrast |>
      mutate(up = mean >= min_effect & low > 0, down = mean <= -min_effect & high < 0) |>
      group_by(contrast, scenario) |>
      summarise(cells = n(), up = sum(up), down = sum(down), .groups = "drop")
    show("Cells with a change of 0.05 or more (H13a: bank_none down in slow and fast; H13b: up in
   fluctuating; H13c: up in constant; H13d: bank_control)", verdict)
    show("M", ci_by(filter(p, h2 > 0), m, scenario, bank, dispersal, h2))
    show("Dominant species in the landscape", regional)
    gamma <- ci_by(p, gamma, scenario, bank, dispersal, h2)
    show("Species left in the landscape (of 10)", gamma)
    result$q13 <- c(result$q13, list(contrast = contrast, verdict = verdict,
                                     regional = regional, gamma = gamma))
  }

  # Question 30 ----
  if (study == "q30") {
    x <- separate(x, disturb, c("layout", "rate"), sep = "_", convert = TRUE)
    p <- per_community(x, layout, rate, dispersal, h2)
    m_all <- ci_by(filter(p, h2 > 0), m, layout, rate, dispersal, h2)
    show("M", m_all)
    # H30a: is the maximum at an intermediate frequency, and above both ends by 0.05?
    peak <- p |>
      filter(h2 > 0, layout == "independent") |>
      group_by(dispersal, h2) |>
      group_modify(\(d, key) {
        w <- d |>
          select(community, rate, m) |>
          pivot_wider(names_from = rate, values_from = m) |>
          select(-community) |>
          as.matrix()
        w <- w[, order(as.numeric(colnames(w)))]
        inside <- replicate(n_boot, {
          v <- colMeans(w[sample(nrow(w), replace = TRUE), ])
          !which.max(v) %in% c(1, length(v))
        })
        v <- colMeans(w)
        tibble(best = as.numeric(names(which.max(v))), inside = mean(inside),
               above_ends = max(v) - max(v[c(1, length(v))]))
      }) |>
      ungroup() |>
      mutate(h30a = inside >= 0.95 & above_ends >= min_effect)
    show("H30a maximum at an intermediate frequency", peak)
    age <- x |>
      filter(h2 > 0, layout == "independent", !is.na(since)) |>
      mutate(age = cut(since, c(-1, 10, 30, 100, 300, 1000))) |>
      group_by(community, dispersal, h2, age) |>
      summarise(m = mean(monopolized), .groups = "drop") |>
      ci_by(m, dispersal, h2, age)
    show("H30b M by steps since the last extinction", age)
    clustered <- p |>
      filter(h2 > 0, rate %in% c(0.001, 0.003, 0.01)) |>
      select(community, layout, rate, dispersal, h2, m) |>
      pivot_wider(names_from = layout, values_from = m) |>
      mutate(d = clustered - independent) |>
      ci_by(d, rate, dispersal, h2)
    show("H30c clustered minus independent", clustered)
    regional <- ci_by(filter(p, layout == "independent"), dominants, rate, dispersal, h2)
    show("Dominant species in the landscape", regional)
    gamma <- ci_by(filter(p, layout == "independent"), gamma, rate, dispersal, h2)
    show("Species left in the landscape (of 10)", gamma)
    result$q30 <- c(result$q30, list(m = m_all, peak = peak, age = age, clustered = clustered,
                                     regional = regional, gamma = gamma))
  }

  # Question 7 ----
  if (study == "q07") {
    # the statistics that need several surveys are missing by design in a single one
    x <- select(x, -any_of(c("cv_population", "cv_site", "cv_regional", "turnover")))
    sets <- list(
      composition = c("alpha", "gamma", "beta", "occupancy", "occupancy_sd", "abundance",
                      "evenness", "evenness_regional", "sad_sd", "dominance"),
      environment = c("decay", "env_r2", "space_r2", "env_pure", "space_pure", "breadth_mean",
                      "breadth_sd", "top_field"),
      phylogeny = c("ses_mpd", "ses_mntd", "niche_k", "niche_dist_cor"),
      species_trait = c("trait_env", "trait_sd", "trait_k", "cwm_cor", "cwm_gap", "top_gap"),
      population_trait = c("itv_share", "itv_slope", "itv_cor", "itv_match", "itv_gain"))
    # rows complete for every set, the same for all; the share left out is reported
    all_stats <- unlist(sets, use.names = FALSE)
    full <- stats::complete.cases(x[all_stats])
    cat("rows left out for a missing statistic:", round(mean(!full), 4), "\n")
    x <- x[full, ]
    ids <- unique(x$community)
    test_id <- sample(ids, round(0.3 * length(ids)))
    test <- x$community %in% test_id
    auc <- function(score, y) {
      r <- rank(score)
      (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y))
    }
    fits <- lapply(seq_along(sets), function(k) {
      vars <- unlist(sets[seq_len(k)], use.names = FALSE)
      train <- data.frame(y = factor(x$model == "evolution"), x[vars])[!test, ]
      # one evolution community for four of the others: weight the classes equally
      f <- ranger::ranger(y ~ ., train, probability = TRUE, num.trees = 1000,
                          class.weights = c(1, 4), num.threads = cores, seed = 1)
      score <- stats::predict(f, x[test, vars])$predictions[, "TRUE"]
      d <- mutate(x[test, ], score = score)
      others <- setdiff(unique(d$model), "evolution")
      by_model <- vapply(others, \(o) {
        e <- filter(d, model %in% c("evolution", o))
        auc(e$score, e$model == "evolution")
      }, 1)
      g <- ranger::ranger(m ~ ., data.frame(m = x$m, x[vars])[!test & x$model == "evolution", ],
                          num.trees = 1000, num.threads = cores, seed = 1)
      e <- x[test & x$model == "evolution", ]
      r2 <- 1 - sum((e$m - stats::predict(g, e)$predictions)^2) / sum((e$m - mean(e$m))^2)
      list(table = tibble(set = names(sets)[k], n_stats = length(vars),
                          auc = auc(d$score, d$model == "evolution"), t(by_model) |> as_tibble(),
                          r2_m = r2), test = d)
    })
    tab <- bind_rows(lapply(fits, `[[`, "table"))
    show("H7a AUC (0.80 detectable, 0.65 to 0.80 weak), against all and each model; H7b R2 of M",
         tab)
    # where the trace shows: AUC by thirds of the parameters, evolution against all the others
    where <- bind_rows(lapply(seq_along(fits), function(k) {
      d <- fits[[k]]$test
      bind_rows(lapply(c("h2", "dispersal", "width"), function(v) {
        e <- filter(d, model == "evolution")
        br <- stats::quantile(e[[v]], 0:3 / 3)
        bind_rows(lapply(1:3, function(b) {
          keep <- d$model != "evolution" & (v == "h2" | (d[[v]] >= br[b] & d[[v]] <= br[b + 1])) |
            d$model == "evolution" & d[[v]] >= br[b] & d[[v]] <= br[b + 1]
          tibble(set = names(sets)[k], parameter = v, third = b,
                 auc = auc(d$score[keep], d$model[keep] == "evolution"))
        }))
      }))
    })) |>
      pivot_wider(names_from = third, values_from = auc, names_prefix = "third_")
    show("Where the trace shows, AUC by thirds of each parameter", where)
    result$q07 <- list(table = tab, where = where)
  }
}

if (!pilot) {
  file <- "data-raw/mono_results.rds"
  old <- if (file.exists(file)) readRDS(file) else list()
  old[names(result)] <- result
  saveRDS(old, file)
}

# Mutation testing of the engine (front 8 of dev/estrategia-bugs.md): one operator or constant of
# a function is changed at a time, and the test files that run the changed line are run, cheapest
# first, until one fails. A change that no test notices is either equivalent (it cannot alter a
# result) or a line whose result no test checks; each survivor is read by hand.
#
# Usage, from the root of the package, on a copy that nobody edits during the run:
#   Rscript data-raw/bughunt_mutants.R <file.R> [mutants, 0 = all] [seed] [workers]
# Outputs, in logs of the temporary directory given by MUTANTS_DIR (default tempdir()):
#   map.rds (test files by line, made once) and mut_<file>.rds (one row per mutant).
# Needs covr, devtools and testthat; the map takes minutes and dynamics.R hours.

# Settings ----
args <- commandArgs(TRUE)
target <- args[1]
n_max <- if (length(args) > 1) as.integer(args[2]) else 0L
seed <- if (length(args) > 2) as.integer(args[3]) else 1L
workers <- if (length(args) > 3) as.integer(args[4]) else 3L
max_files <- 40  # test files tried per mutant, cheapest first
limit <- 150     # seconds for one mutant; a timeout counts as detected
pkg <- normalizePath(".")
base <- Sys.getenv("MUTANTS_DIR", tempdir())
out <- file.path(base, paste0("mut_", sub("[.]R$", "", target), ".rds"))
Sys.setenv(NOT_CRAN = "true", CI = "true")
suppressMessages(devtools::load_all(pkg, quiet = TRUE))
library(testthat)
options(comdynamite.cite = FALSE)
ns <- asNamespace("comdynamite")

# 1. Which test files run each line, and how long each takes ----
targets <- c("dynamics.R", "trophic.R", "evolution.R")
stopifnot(target %in% targets)
one <- function(f) {
  t0 <- proc.time()[["elapsed"]]
  covr:::clear_counters()
  covr:::trace_environment(ns)
  r <- tryCatch(as.data.frame(test_file(f, package = "comdynamite", load_package = "none",
                                        reporter = "silent", stop_on_failure = FALSE)),
                error = function(e) conditionMessage(e))
  k <- as.list(covr:::.counters)
  k <- k[vapply(k, function(x) isTRUE(x$value > 0), logical(1))]
  hits <- do.call(rbind, lapply(k, function(x) {
    s <- x$srcref
    data.frame(file = basename(attr(s, "srcfile")$filename), first = s[1], last = s[3])
  }))
  list(test = basename(f), time = proc.time()[["elapsed"]] - t0,
       bad = if (is.character(r)) r else sum(r$failed) + sum(r$error),
       n = if (is.character(r)) 0 else sum(r$nb), hits = hits[hits$file %in% targets, ])
}
map_file <- file.path(base, "map.rds")
if (!file.exists(map_file)) {
  files <- list.files(file.path(pkg, "tests/testthat"), "^test-.*[.]R$", full.names = TRUE)
  # in forks, so that the traces do not reach this session
  saveRDS(parallel::mclapply(files, one, mc.cores = workers, mc.preschedule = FALSE), map_file)
}
map <- Filter(is.list, readRDS(map_file))

# 2. The mutants ----
hits <- do.call(rbind, lapply(map, function(x) if (NROW(x$hits)) {
  cbind(x$hits[x$hits$file == target, ], test = rep(x$test, sum(x$hits$file == target)),
        time = rep(x$time, sum(x$hits$file == target)))
}))
path <- file.path(pkg, "R", target)
lines <- readLines(path, encoding = "UTF-8")
exprs <- parse(path, keep.source = TRUE, encoding = "UTF-8")
pd <- utils::getParseData(exprs)
pd <- pd[pd$terminal, ]
swap <- c("<" = "<=", "<=" = "<", ">" = ">=", ">=" = ">", "==" = "!=", "!=" = "==", "+" = "-",
          "-" = "+", "*" = "/", "/" = "*", "&&" = "||", "||" = "&&", "&" = "|", "|" = "&",
          "TRUE" = "FALSE", "FALSE" = "TRUE")
is_op <- pd$token %in% c("LT", "LE", "GT", "GE", "EQ", "NE", "AND", "AND2", "OR", "OR2",
                         "'+'", "'-'", "'*'", "'/'")
is_num <- pd$token == "NUM_CONST"
m <- pd[is_op | is_num, c("line1", "col1", "col2", "text", "token")]
m$new <- ifelse(m$text %in% names(swap), swap[m$text],
                ifelse(grepl("L$", m$text), paste0(suppressWarnings(as.integer(sub("L", "", m$text))) + 1L, "L"),
                       ifelse(m$text %in% c("NA", "Inf", "NULL"), NA,
                              suppressWarnings(as.numeric(m$text)) + 1)))
m <- m[!is.na(m$new), ]
# `call. = FALSE` only changes how an error is printed
m <- m[!mapply(function(l, c) grepl("call[.] = $", substr(lines[l], 1, c - 1)), m$line1, m$col1), ]
# only inside functions of the top level
top <- lapply(seq_along(exprs), function(i) {
  e <- exprs[[i]]; s <- attr(exprs, "srcref")[[i]]
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
      identical(e[[3]][[1]], as.name("function"))) {
    data.frame(name = as.character(e[[2]]), first = s[1], last = s[3])
  }
})
top <- do.call(rbind, top)
m$fun <- vapply(m$line1, function(l) {
  i <- which(top$first <= l & top$last >= l); if (length(i)) top$name[i[1]] else NA_character_
}, "")
m <- m[!is.na(m$fun), ]
set.seed(seed)
if (n_max > 0 && n_max < nrow(m)) m <- m[sort(sample(nrow(m), n_max)), ]
cat(target, "mutants", nrow(m), "\n")
run <- function(i) {
  x <- m[i, ]
  t0 <- proc.time()[["elapsed"]]
  # the test files of the smallest traced expressions that hold the line
  h <- hits[hits$first <= x$line1 & hits$last >= x$line1, ]
  if (NROW(h)) h <- h[h$last - h$first == min(h$last - h$first), ]
  tests <- unique(h[order(h$time), c("test", "time")])
  answer <- function(status, by = NA, tried = 0) {
    data.frame(x, status = status, by = by, tried = tried, files = NROW(tests),
               secs = round(proc.time()[["elapsed"]] - t0, 1))
  }
  if (!NROW(tests)) return(answer("no_test"))
  r <- top[match(x$fun, top$name), ]
  new <- lines
  new[x$line1] <- paste0(substr(new[x$line1], 1, x$col1 - 1), x$new,
                         substr(new[x$line1], x$col2 + 1, nchar(new[x$line1])))
  ok <- tryCatch({
    f <- eval(parse(text = new[r$first:r$last], keep.source = FALSE)[[1]][[3]], ns)
    unlockBinding(x$fun, ns); assign(x$fun, f, ns)
    # the attached copy and the table of S3 methods
    pe <- as.environment("package:comdynamite")
    if (exists(x$fun, pe, inherits = FALSE)) {
      try(unlockBinding(x$fun, pe), silent = TRUE); assign(x$fun, f, pe)
    }
    s3 <- get(".__S3MethodsTable__.", ns)
    if (exists(x$fun, s3, inherits = FALSE)) assign(x$fun, f, s3)
    TRUE
  }, error = function(e) FALSE)
  if (!ok) return(answer("not_built"))
  tests <- utils::head(tests, max_files)
  for (k in seq_len(nrow(tests))) {
    left <- limit - (proc.time()[["elapsed"]] - t0)
    if (left < 1) return(answer("time_over", tried = k - 1))
    bad <- tryCatch({
      setTimeLimit(elapsed = max(20, 6 * tests$time[k]), transient = TRUE)
      a <- as.data.frame(suppressMessages(suppressWarnings(
        test_file(file.path(pkg, "tests/testthat", tests$test[k]), package = "comdynamite",
                  load_package = "none", reporter = "silent", stop_on_failure = FALSE))))
      setTimeLimit()
      sum(a$failed) + sum(a$error) > 0
    }, error = function(e) TRUE)
    setTimeLimit()
    if (bad) return(answer("killed", tests$test[k], k))
  }
  answer(if (nrow(tests) < length(unique(h$test))) "survived_part" else "survived",
         tried = nrow(tests))
}
res <- parallel::mclapply(seq_len(nrow(m)), run, mc.cores = workers, mc.preschedule = FALSE)
lost <- !vapply(res, is.data.frame, logical(1))
r <- do.call(rbind, res[!lost])
if (any(lost)) r <- rbind(r, data.frame(m[lost, ], status = "lost", by = NA, tried = 0, files = 0, secs = NA))
saveRDS(r, out)
print(table(r$status))
cat("seconds of work", sum(r$secs, na.rm = TRUE), "\n")
s <- r[!r$status %in% c("killed"), c("line1", "col1", "fun", "text", "new", "status", "tried", "files", "secs")]
print(s, row.names = FALSE)

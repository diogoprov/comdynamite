## Submission

This is a new submission.

## Test environments

* local macOS (aarch64), R 4.6.2: `R CMD check --as-cran`, once with every suggested package
  installed and once without the two that are not on CRAN (`_R_CHECK_FORCE_SUGGESTS_=false`).
* GitHub Actions: macOS, Windows and Ubuntu (R release, devel and oldrel-1).

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission. Suggested packages not in mainstream repositories: `cmdstanr` and
  `treeshapesim`. Both are available from the r-universe repositories listed in
  `Additional_repositories`, and every use of them (examples, tests and vignettes) is
  conditional on `requireNamespace()` or `skip_if_not_installed()`, so the package checks
  cleanly without them.

## Check time

Slow tests are skipped on CRAN. On Linux with R 4.3.3 and without the suggested packages, the
check of tests and examples took 4.7 minutes, without the vignettes and the manual. With the
suggested packages, the examples took 2.3 minutes and those in `\donttest` 3.3 minutes.

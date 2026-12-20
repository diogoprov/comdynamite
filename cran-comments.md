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

With every suggested package installed, the local check took about 7.5 minutes, of which the
tests took about 3 minutes and the examples about 50 seconds (2.5 minutes with
`--run-donttest`). Without `cmdstanr` and `treeshapesim` it took about 6 minutes.

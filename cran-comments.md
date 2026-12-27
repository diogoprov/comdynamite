## Submission

This is a new submission.

## Test environments

* local Ubuntu 24.04, R 4.3.3: `R CMD check --as-cran`, without the manual and with every
  suggested package installed except `cmdstanr`; and a second check in which the examples and
  tests see only the strong dependencies and the test packages (`_R_CHECK_DEPENDS_ONLY_=true`).
* GitHub Actions: macOS, Windows and Ubuntu (R release), and Ubuntu (R devel and oldrel-1).

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission. Suggested packages not in mainstream repositories: `cmdstanr` and
  `treeshapesim`. Both are available from the r-universe repositories listed in
  `Additional_repositories`, and every use of them (examples, tests and vignettes) is
  conditional on `requireNamespace()` or `skip_if_not_installed()`, so the package checks
  cleanly without them.

The local checks gave other notes. Those of `--as-cran` come from the machine: `cmdstanr` was
not installed there, the current time could not be verified, and its network blocks GitHub and
ORCID, so their URLs could not be checked. The second check, without `--as-cran`, also noted one
marked UTF-8 string in the data.

## Check time

The whole test suite takes about 6 minutes on win-builder, so on CRAN only a selection of the
test files runs (`tests/testthat.R`): the engine, its options, the analyses and the checks of
the input. All of them run on the five platforms of GitHub Actions. With the selection, the
local check with `--as-cran` took 6.4 minutes: 1.6 for the examples, 2.1 for the examples with
`\donttest` and 0.6 for the tests.

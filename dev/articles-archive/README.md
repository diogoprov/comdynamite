# Archived articles

These files are the original sources of pkgdown articles and vignettes that were removed
from the site on 2026-12-07 and merged into fewer pages. They are kept unchanged for
reference and are not built (`dev/` is in `.Rbuildignore`). Paths to caches and images
inside them are those of their former location, so they do not render from here without
copying the files they need.

| Archived file | Former location | Merged into |
|---|---|---|
| `dispersal-disturbance.Rmd` | `vignettes/articles/` | `vignettes/articles/landscapes-time.Rmd` (`#dispersal-kernel`) |
| `watching-assembly.Rmd` | `vignettes/articles/` | `vignettes/articles/landscapes-time.Rmd` (`#watching-assembly`) |
| `correlated-traits.Rmd` | `vignettes/articles/` | `vignettes/articles/traits-tree.Rmd` (`#correlated-traits`) |
| `branch-rates.Rmd` | `vignettes/` (CRAN vignette) | `vignettes/articles/traits-tree.Rmd` (`#branch-rates`); its cache is now `vignettes/articles/branch-rates.rds` |
| `herodotools.Rmd` | `vignettes/articles/` | `vignettes/articles/traits-tree.Rmd` (`#herodotools`) |
| `rates-assembly.Rmd`, `rates-assembly.rds` | `vignettes/articles/` | summarised in one paragraph of `vignettes/articles/traits-tree.Rmd` (`#rates-assembly`); the full study is kept only here |
| `quantitative-genetics.Rmd` | `vignettes/articles/` | `vignettes/articles/evolution-ecological-time.Rmd` (`#quantitative-genetics`) |
| `validation-individuals.Rmd` | `vignettes/articles/` | `vignettes/articles/evolution-ecological-time.Rmd` (`#individual-based-engine`) |
| `selection-gradients.Rmd` | `vignettes/articles/` | `vignettes/articles/sampling-individuals.Rmd` (`#selection-gradients`) |
| `wright.Rmd` | `vignettes/articles/` | `vignettes/articles/sampling-individuals.Rmd` (`#wright`) |
| `phylogenetic-structure.Rmd` | `vignettes/` (CRAN vignette) | `vignettes/evaluating-methods.Rmd` (`#phylogenetic-structure`); its cache stays at `vignettes/phylogenetic-structure.rds` |

The section "Planning a field study of trait variation" of `vignettes/abc.Rmd` was moved to
`vignettes/articles/sampling-individuals.Rmd` (`#field-study`) on the same date.

`defence-gradient-full.Rmd` is the full version of `vignettes/articles/defence-gradient.Rmd` before
its two post hoc tests (D5 and the spatial scale of dispersal) were condensed into one paragraph.
Its animation `defence_clones.gif` was replaced by the static figure `defence_clones.png` and
remains in the git history.

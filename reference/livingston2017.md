# Protists in microcosm landscapes with a predator

Abundances of two bacterivorous ciliates, *Paramecium* and *Colpidium*,
and the presence of their predator *Didinium* in landscapes of 100
microcosms (patches on a 10 x 10 lattice), from the experiment of
Livingston et al. (2017). Half of the patches of each landscape received
seeds as an extra resource (`seeded`), in a fixed layout per replicate,
and the landscapes were disturbed at three levels. Patches were sampled
from week 2 to week 6; *Didinium* was added after the sampling of week
2, so its presence is `NA` there. The data are the public deposit of the
authors under CC0, and the script is `data-raw/livingston2017.R`, which
also lists six of about 5000 presences where the counts and the points
the article used for K-cross functions differ.

## Usage

``` r
livingston2017
```

## Format

A data frame with 3900 rows, one per patch, replicate, disturbance and
week, and the columns `replicate` (1 to 3), `disturbance` (factor: none,
intermediate, high), `week` (2 to 6; replicate 1 has weeks 2, 3 and 6
only), `patch` (1 to 100), `x` and `y` (position on the lattice, 1 to
10), `seeded` (logical), `didinium` (logical presence) and the counts
`paramecium` and `colpidium`.

## Source

Livingston, G., Fukumori, K., Provete, D. B., Kawachi, M., Takamura, N.,
& Leibold, M. A. (2018). Data from: Predators regulate prey species
sorting and spatial distribution in microbial landscapes. Dryad.
[doi:10.5061/dryad.79hb8](https://doi.org/10.5061/dryad.79hb8)

## References

Livingston, G., Fukumori, K., Provete, D. B., Kawachi, M., Takamura, N.,
& Leibold, M. A. (2017). Predators regulate prey species sorting and
spatial distribution in microbial landscapes. *Journal of Animal
Ecology*, 86, 501–510.
[doi:10.1111/1365-2656.12639](https://doi.org/10.1111/1365-2656.12639)

## Examples

``` r
# occupancy of Paramecium with and without the predator, after week 2
d <- livingston2017[livingston2017$week > 2, ]
tapply(d$paramecium > 0, list(didinium = d$didinium, seeded = d$seeded), mean)
#>         seeded
#> didinium     FALSE      TRUE
#>    FALSE 0.8784666 0.9107296
#>    TRUE  0.3613139 0.2985075
```

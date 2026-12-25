# Environment that changes over time

Adds to the environment of each site a deviation that follows an
independent first-order autoregressive process with lag-one
autocorrelation `rho` and stationary standard deviation `sd`, starting
from its stationary distribution. This is a simple generator of temporal
autocorrelation, not the one used by Thompson et al. (2020).

## Usage

``` r
env_over_time(env, n_steps, rho = 0.9, sd = 5, trend = 0, start = 1)
```

## Arguments

- env:

  Environment of each site, e.g. the `env` of an `mc_landscape`.

- n_steps:

  Number of time steps: one whole number, 1 or more.

- rho:

  Lag-one autocorrelation of the deviations: one number in \[0, 1).

- sd:

  Stationary standard deviation of the deviations: one number, 0 or
  more.

- trend:

  Change of the environment per step from `start` on: one finite number,
  or one per site.

- start:

  First step of the trend: one whole number, 1 or more.

## Value

Matrix with one row per site and one column per time step, for the
`env_time` argument of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md).

## Details

With `trend`, the environment also changes steadily from step `start`
on: at step \\t \ge\\ `start` it is shifted by `trend` \\\times (t -
start + 1)\\, so that `start` is the first step that differs. The
deviations are drawn as without a trend, so the same seed gives the same
deviations.
[`critical_rate()`](https://provetelab.org/comdynamite/reference/critical_rate.md)
gives the fastest trend that each species can follow by evolution.

## See also

Other landscapes:
[`dispersal_kernel()`](https://provetelab.org/comdynamite/reference/dispersal_kernel.md),
[`env_pulse()`](https://provetelab.org/comdynamite/reference/env_pulse.md),
[`env_river()`](https://provetelab.org/comdynamite/reference/env_river.md),
[`env_seasonal()`](https://provetelab.org/comdynamite/reference/env_seasonal.md),
[`env_space_time()`](https://provetelab.org/comdynamite/reference/env_space_time.md),
[`landscape_grid()`](https://provetelab.org/comdynamite/reference/landscape_grid.md),
[`landscape_implicit()`](https://provetelab.org/comdynamite/reference/landscape_implicit.md),
[`landscape_matrix()`](https://provetelab.org/comdynamite/reference/landscape_matrix.md),
[`landscape_points()`](https://provetelab.org/comdynamite/reference/landscape_points.md),
[`landscape_river()`](https://provetelab.org/comdynamite/reference/landscape_river.md),
[`river_covariance()`](https://provetelab.org/comdynamite/reference/river_covariance.md),
[`river_floods()`](https://provetelab.org/comdynamite/reference/river_floods.md),
[`river_network()`](https://provetelab.org/comdynamite/reference/river_network.md)

## Examples

``` r
set.seed(1)
e <- env_over_time(c(20, 50, 80), n_steps = 100, rho = 0.95, sd = 5)
matplot(t(e), type = "l", lty = 1, xlab = "step", ylab = "environment")

# warming of 0.2 per step from step 50 on
e2 <- env_over_time(c(20, 50, 80), n_steps = 100, sd = 2, trend = 0.2, start = 50)
matplot(t(e2), type = "l", lty = 1, xlab = "step", ylab = "environment")
```

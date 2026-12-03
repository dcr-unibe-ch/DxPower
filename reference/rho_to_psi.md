# Convert between correlation and discordance for paired binary data

For one endpoint of a paired design, the two tests give a pair of binary
results with marginal probabilities `p1` (comparator) and `p2`
(experimental). The joint distribution is fixed by the marginals and
either the discordance \\\psi = P(\mathrm{results\\ differ})\\ or the
correlation (phi coefficient) \\\rho\\, where \\p\_{11}\\ is the
probability that both tests are positive: \$\$p\_{11} = \frac{p_1 +
p_2 - \psi}{2}, \qquad \rho = \frac{p\_{11} - p_1
p_2}{\sqrt{p_1(1-p_1)p_2(1-p_2)}}.\$\$ `rho_to_psi()` and `psi_to_rho()`
convert between the two. Both parameters are restricted to the range of
Stark et al. (2022, Eq. 10), \\\|p_1 - p_2\| \le \psi \le p_1 + p_2 - 2
p_1 p_2\\. The upper end is the discordance of uncorrelated tests, so
this range is \\0 \le \rho \le \rho\_{max}\\: negative correlation (the
tests tend to err on different subjects) is not considered. A value
outside the range is an error.

## Usage

``` r
rho_to_psi(p1, p2, rho, name = "rho")

psi_to_rho(p1, p2, psi, name = "psi")
```

## Arguments

- p1, p2:

  Marginal probabilities (sensitivity or specificity) of the two tests,
  strictly between 0 and 1.

- rho:

  Correlation between the two binary results.

- name:

  Name used in error messages.

- psi:

  Discordance probability.

## Value

A single number: \\\psi\\ for `rho_to_psi()`, \\\rho\\ for
`psi_to_rho()`.

## See also

[`paired_bounds`](https://dcr-unibe-ch.github.io/DxPower/reference/paired_bounds.md)
for the feasible ranges of an entire design.

## Examples

``` r
rho_to_psi(0.81, 0.90, rho = 0.4)
#> [1] 0.1578478
psi_to_rho(0.81, 0.90, psi = 0.09)
#> [1] 0.6882472
```

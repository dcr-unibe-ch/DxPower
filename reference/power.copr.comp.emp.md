# Empirical (simulated) power - Unpaired comparative design

Monte Carlo estimate of the probability that both co-primary endpoints
are declared significant in an unpaired comparative design. Unlike the
single-test design, the comparator proportion is itself estimated from a
sample of the same size, so the result is *not* the same as
[`power.copr.emp`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.emp.md)
with `se.min = se.c`: the test statistic has the variance of a
difference of two estimated proportions.

## Usage

``` r
power.copr.comp.emp(
  n_dis,
  n_nondis,
  se.c,
  se.e,
  sp.c,
  sp.e,
  alpha = 0.025,
  delta.se = 0,
  delta.sp = 0,
  type.se = c("sup", "ni"),
  type.sp = c("sup", "ni"),
  variance = c("unpooled", "pooled"),
  alternative = c("one.sided", "two.sided"),
  n_sim = 10000
)
```

## Arguments

- n_dis, n_nondis:

  Number of diseased and non-diseased individuals *per arm*.

- se.c:

  Sensitivity of the comparator test.

- se.e:

  Sensitivity of the experimental test.

- sp.c:

  Specificity of the comparator test.

- sp.e:

  Specificity of the experimental test.

- alpha:

  Type I error level per endpoint (default 0.025). It is the one-sided
  level unless `alternative = "two.sided"`, in which case the critical
  value uses `alpha / 2`.

- delta.se:

  Non-inferiority margin for sensitivity (used only if
  `type.se = "ni"`).

- delta.sp:

  Non-inferiority margin for specificity (used only if
  `type.sp = "ni"`).

- type.se:

  Type of hypothesis for sensitivity: `"sup"` (superiority, default) or
  `"ni"` (non-inferiority).

- type.sp:

  Type of hypothesis for specificity: `"sup"` (superiority, default) or
  `"ni"` (non-inferiority).

- variance:

  Variance estimate in the test statistic: `"unpooled"` (default) or
  `"pooled"`. (The `"null"` option of
  [`power.copr.comp.test`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.test.md)
  uses the true comparator variance and has no empirical counterpart.)

- alternative:

  `"one.sided"` (default) or `"two.sided"`.

- n_sim:

  Number of simulation replications.

## Value

Named numeric vector with the empirical power. `se` and `sp` are the
proportions of the `n_sim` replications in which the sensitivity and the
specificity endpoint is rejected, respectively. `overall` the proportion
in which *both* are rejected.

## Details

In each replication the true positives of the comparator and the
experimental test are drawn independently from \\\mathrm{Bin}\\(`n_dis`,
`se.c`) and \\\mathrm{Bin}\\(`n_dis`, `se.e`), and the true negatives
from \\\mathrm{Bin}\\(`n_nondis`, `sp.c`) and
\\\mathrm{Bin}\\(`n_nondis`, `sp.e`). With the observed sensitivities
\\\widehat{\mathrm{Se}}\_C\\ and \\\widehat{\mathrm{Se}}\_E\\ (counts
divided by `n_dis`), the sensitivity endpoint is rejected if
\$\$\frac{\widehat{\mathrm{Se}}\_E - \widehat{\mathrm{Se}}\_C +
\delta\_{\mathrm{Se}}}{\widehat{\mathrm{se}}} \> z\_{1-\alpha},\$\$
where \\\delta\_{\mathrm{Se}}\\ is `delta.se` for `type.se = "ni"` and 0
for superiority, and \\\widehat{\mathrm{se}}\\ is the standard error of
the difference, from the unpooled variance or the pooled proportion
\\(\widehat{\mathrm{Se}}\_C + \widehat{\mathrm{Se}}\_E)/2\\ (see
`variance`). The specificity endpoint is analogous, with `n_nondis`,
`sp.c`, `sp.e`, `delta.sp` and `type.sp`. Replications with a zero
standard error and a zero numerator count as not rejected.

## See also

[`power.copr.comp.test`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.test.md),
[`power.copr.emp`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.emp.md)

## Examples

``` r
set.seed(1)
power.copr.comp.emp(n_dis = 150, n_nondis = 100,
                             se.c = 0.75, se.e = 0.85,
                             sp.c = 0.65, sp.e = 0.75,
                             alpha = 0.025)
#> overall      se      sp 
#>  0.2124  0.5932  0.3552 
```

# Feasible ranges of discordance and correlation for a paired design

Before running
[`power.copr.comp.test`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.test.md)
with `design = "paired"`, shows which discordance (`psi.d`, `psi.nd`) or
correlation (`rho.d`, `rho.nd`) values are possible given the assumed
sensitivities and specificities. The range is that of Stark et al.
(2022, Eq. 10), \\\|c - e\| \le \psi \le c + e - 2ce\\ (\\c\\, \\e\\:
comparator and experimental sensitivity or specificity), which
corresponds to correlations between 0 and a maximum, see
[`rho_to_psi`](https://dcr-unibe-ch.github.io/DxPower/reference/rho_to_psi.md).
Values outside it are an error in
[`power.copr.comp.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.test.md).
If no discordance or correlation is given there, the lower bound
`psi.min` is used.

## Usage

``` r
paired_bounds(se.c, se.e, sp.c, sp.e)
```

## Arguments

- se.c, se.e:

  Sensitivity of the comparator and the experimental test.

- sp.c, sp.e:

  Specificity of the comparator and the experimental test.

## Value

A data frame with one row per endpoint (the diseased group for
sensitivity, the non-diseased group for specificity) and columns
`psi.min`, `psi.max` (range of the discordance) and `rho.min`, `rho.max`
(the correlation range it corresponds to). `rho.min` is always 0, and
`psi.min` corresponds to `rho.max`.

## References

Stark, M., Hesse, M., Brannath, W., & Zapf, A. (2022). Blinded sample
size re-estimation in a comparative diagnostic accuracy study. *BMC
Medical Research Methodology*, 22, 115.
[doi:10.1186/s12874-022-01564-2](https://doi.org/10.1186/s12874-022-01564-2)

## See also

[`rho_to_psi`](https://dcr-unibe-ch.github.io/DxPower/reference/rho_to_psi.md),
[`power.copr.comp.test`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.test.md)

## Examples

``` r
paired_bounds(se.c = 0.81, se.e = 0.90, sp.c = 0.66, sp.e = 0.80)
#>      endpoint psi.min psi.max rho.min   rho.max
#> 1 sensitivity    0.09   0.252       0 0.6882472
#> 2 specificity    0.14   0.404       0 0.6966305
```

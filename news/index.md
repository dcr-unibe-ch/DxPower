# Changelog

## DxPower 0.3.0

*extensive documentation* unpaired results now optionally state that n
is per arm \*Added tests reproducing conventional sample-size and power
results from Table 1 of Stark and Zapf (2020).

## DxPower 0.2.0

Extensive overhaul if package functions

### Functions

- [`power.copr.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.test.md):
  power or sample size of a single-test design (superiority against
  fixed minimum sensitivity and specificity), with Wald or logit
  approximation. Give exactly one of `N` or `power`.
- [`power.copr.comp.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.test.md):
  comparative designs, unpaired and paired, with superiority or
  non-inferiority per endpoint. The paired design uses the discordance
  (`psi.d`, `psi.nd`) or the phi correlation (`rho.d`, `rho.nd`) of the
  two tests.
- [`paired_bounds()`](https://dcr-unibe-ch.github.io/DxPower/reference/paired_bounds.md),
  [`rho_to_psi()`](https://dcr-unibe-ch.github.io/DxPower/reference/rho_to_psi.md)
  and
  [`psi_to_rho()`](https://dcr-unibe-ch.github.io/DxPower/reference/rho_to_psi.md):
  feasible range of the discordance and correlation and conversion
  between them.
- [`ss.copr.conv()`](https://dcr-unibe-ch.github.io/DxPower/reference/ss.copr.conv.md):
  conventional single-test sample size (per-endpoint sample size divided
  by prevalence, maximum over the endpoints).
- [`power.copr.emp()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.emp.md)
  and
  [`power.copr.comp.emp()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.emp.md):
  Monte Carlo power for the single-test and the unpaired design.

### Exact power

- `exact = TRUE` computes exact binomial power (single-test and unpaired
  designs). This is an **experimental** feature and it needs further
  development and testing.

### Behaviour

- Overall power is the product of the endpoint powers (the diseased and
  non-diseased samples are independent).
- Inputs are validated (probabilities, sample sizes, `n_sim`). A warning
  is given if the effective one-sided level is above 0.025.
- Results are of class `power.htest`.

## DxPower 0.1.0

- Initial dev version.

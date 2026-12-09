# DxPower

The goal of `DxPower` is to provide functions for sample size
calculation and power evaluation in confirmatory diagnostic accuracy
studies with binary co-primary endpoints (sensitivity and specificity).

The methodology is based on asymptotic normal approximations and an
intersection–union testing (IUT) framework, in which overall study
success requires rejection of both endpoint-specific null
hypotheses.While no multiplicity adjustment is required to control the
overall Type I error rate, the impact on overall power must be
considered in sample size planning. This is in line with regulatory
guidance (EMA 2009; FDA 2022).

## Installation

The package is available from
[R-universe](https://dcr-unibe-ch.r-universe.dev):

``` r

install.packages("DxPower", repos = c("https://dcr-unibe-ch.r-universe.dev", "https://cloud.r-project.org"))
```

Alternatively, you can install the development version of DxPower from
[GitHub](https://github.com/) with:

``` r

# install.packages("devtools")
devtools::install_github("CTU-Bern/DxPower")
```

``` r

library(DxPower)
```

## Current Implementation Status

The current version supports sample size calculation and power
evaluation for confirmatory diagnostic accuracy studies with:

- **Binary co-primary endpoints:** Sensitivity and specificity, jointly
  evaluated using an intersection-union testing (IUT) framework.

- **Single-test designs:** Evaluation of an experimental diagnostic test
  against a reference standard, using superiority hypotheses to test
  whether sensitivity and specificity exceed predefined minimum
  acceptable values (fixed null hypothesis values).

- **Comparative designs:** Comparison of two diagnostic test (an
  experimental test with a comparator test), both evaluated against a
  reference standard. Paired and unpaired designs are supported, with
  superiority and non-inferiority hypotheses (or combinations of both
  hypotheses). In paired designs, the same participants undergo both
  tests, whereas in unpaired designs, participants are allocated to
  either the experimental or comparator test.

- **Statistical methods:** Asymptotic normal approximations (Wald-type
  or logit) for single-test designs, Wald-type methods for unpaired
  comparisons, and Miettinen-based and Liu score methods for paired
  comparisons. Exact binomial power calculations are also available for
  single-test designs and for unpaired comparisons only (experimental).

Extensions to continuous endpoints and more general co-primary
objectives are planned.

## Functions

### Overview

| Functions | Purpose |
|----|----|
| [`power.copr.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.test.md) | Sample size (`power` given) or power (`N` given), single-test design |
| [`power.copr.comp.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.test.md) | Sample size or power, comparative unpaired or paired design |
| [`ss.copr.conv()`](https://dcr-unibe-ch.github.io/DxPower/reference/ss.copr.conv.md) | Conventional per-endpoint sample size, single-test design |
| [`power.copr.emp()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.emp.md) | Empirical (Monte Carlo) power, single-test design |
| [`power.copr.comp.emp()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.emp.md) | Empirical (Monte Carlo) power, unpaired comparative design |
| **Helper Functions** |  |
| [`paired_bounds()`](https://dcr-unibe-ch.github.io/DxPower/reference/paired_bounds.md) | Supported ranges of discordance probabilities and correlations, paired comparative design |
| [`rho_to_psi()`](https://dcr-unibe-ch.github.io/DxPower/reference/rho_to_psi.md) | Conversion of correlation to discordance probability, paired comparative design |
| [`psi_to_rho()`](https://dcr-unibe-ch.github.io/DxPower/reference/rho_to_psi.md) | Conversion of discordance probability to correlation, paired comparative design |

All sample size and power functions return an object of class
`power.htest`.

## Example

### Single-test design: Required Sample Size

``` r


res <- power.copr.test(
  power = 0.80,  # Target overall study power
  prev = 0.50,   # Assumed disease prevalence
  se.e = 0.85,   # Expected sensitivity
  se.min = 0.70, # Minimum acceptable sensitivity
  sp.e = 0.85,   # Expected specificity
  sp.min = 0.65, # Minimum acceptable specificity
  alpha = 0.025  # One-sided significance level
)

res
#> 
#>      Single-test design (sample size calculation)
#>               Wald normal approximation 
#> 
#>               n = 134
#>           n_dis = 67
#>        n_nondis = 67
#>            prev = 0.5
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8018057
#>        power_se = 0.8220385
#>        power_sp = 0.9753871
#>       ci_method = wald
#>           exact = FALSE
#>    target_power = 0.8
#> 
#> NOTE: n is the total sample size.
```

### Single-test design: Achieved power for fixed sample size

``` r


pow <- power.copr.test(
  N = res$n,     # Total fixed sample size (from the previous example)
  prev = 0.50,   # Assumed disease prevalence
  se.e = 0.85,   # Expected sensitivity
  se.min = 0.70, # Minimum acceptable sensitivity
  sp.e = 0.85,   # Expected specificity
  sp.min = 0.65, # Minimum acceptable specificity
  alpha = 0.025  # One-sided significance level
)

pow
#> 
#>      Single-test design (power calculation)
#>            Wald normal approximation 
#> 
#>               n = 134
#>           n_dis = 67
#>        n_nondis = 67
#>            prev = 0.5
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8018057
#>        power_se = 0.8220385
#>        power_sp = 0.9753871
#>       ci_method = wald
#>           exact = FALSE
#> 
#> NOTE: n is the total sample size.
```

### Comparative Design: Required Sample Size

``` r

# Check feasible discordance bounds for both endpoints
paired_bounds(se.c = 0.75, se.e = 0.85, sp.c = 0.65, sp.e = 0.75)
#>      endpoint psi.min psi.max rho.min   rho.max
#> 1 sensitivity     0.1   0.325       0 0.7276069
#> 2 specificity     0.1   0.425       0 0.7867958

power.copr.comp.test(
  power = 0.80,       # Target overall study power
  prev = 0.60,        # Assumed disease prevalence
  design="paired",
  se.c = 0.75,        # Expected sensitivity of the comparator test
  se.e = 0.85,        # Expected sensitivity of the experimental test
  sp.c = 0.65,        # Expected specificity of the comparator test
  sp.e = 0.75,        # Expected specificity of the experimental test
  alpha = 0.025,      # One-sided significance level
  psi.d  = 0.10,      # minimum discordance among diseased participants (default)
  psi.nd = 0.10       # minimum discordance among non-diseased participants (default)
)
#> 
#>      Comparative paired design (sample size calculation)
#>            Score normal approximation (Miettinen) 
#> 
#>               n = 143
#>           n_dis = 85.8
#>        n_nondis = 57.2
#>            prev = 0.6
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8018167
#>        power_se = 0.9794863
#>        power_sp = 0.8186095
#>    target_power = 0.8
#>         type.se = sup
#>         type.sp = sup
#>           psi.d = 0.1
#>          psi.nd = 0.1
#> 
#> NOTE: n is the total sample size.
```

## References

EMA. 2009. *Guideline on Clinical Evaluation of Diagnostic Agents*.
Scientific Guideline CPMP/EWP/1119/98/Rev. 1. European Medicines Agency.
<https://www.ema.europa.eu/en/documents/scientific-guideline/guideline-clinical-evaluation-diagnostic-agents-revision-1_en.pdf>.

FDA. 2022. *Multiple Endpoints in Clinical Trials*. Guidance for
Industry. U.S. Food and Drug Administration.
<https://www.fda.gov/media/162416/download>.

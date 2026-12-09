# Comparative design

## Introduction

In contrast to a single-test design, where diagnostic performance is
evaluated against prespecified minimum acceptable values, a comparative
design compares two diagnostic tests: an experimental test and a
comparator test. Both tests are evaluated against the same reference
standard.

The objective is to demonstrate superiority or non-inferiority of the
experimental test relative to the comparator test in terms of
sensitivity and specificity. Superiority or non-inferiority can be
specified separately for each endpoint.

Two comparative designs are supported:

| Design | Description |
|:---|:---|
| Paired | Each participant undergoes both diagnostic tests and the reference standard. |
| Unpaired | Each participant undergoes one of the two diagnostic tests and the reference standard. |

The general statistical framework for co-primary endpoints, overall
power and sample size determination is described in the
[`vignette("DxPower")`](https://dcr-unibe-ch.github.io/DxPower/articles/DxPower.md).
Additional design-specific planning assumptions are described in the
following sections.

Load the package into your R session:

``` r

library(DxPower)
```

Detailed function documentation can be accessed using:

``` r

?power.copr.comp.test # comparative design
```

### Superiority and non-inferiority

Let \\E\\ denote the experimental diagnostic test and \\C\\ the
comparator diagnostic test.

| Endpoint | Experimental test | Comparator test | Difference |
|:---|:--:|:--:|:--:|
| Sensitivity | \\\mathrm{Se}\_E\\ | \\\mathrm{Se}\_C\\ | \\d\_{\mathrm{Se}}=\mathrm{Se}\_E-\mathrm{Se}\_C\\ |
| Specificity | \\\mathrm{Sp}\_E\\ | \\\mathrm{Sp}\_C\\ | \\d\_{\mathrm{Sp}}=\mathrm{Sp}\_E-\mathrm{Sp}\_C.\\ |

Positive differences indicate better performance of the experimental
test for the corresponding endpoint.

Sensitivity is the probability of a positive test result among diseased
individuals. Specificity is the probability of a negative test result
among non-diseased individuals. Disease status is determined using the
reference standard.

## Hypotheses

### Superiority

The objective is to demonstrate that the experimental test performs
better than the comparator test. The global null and alternative
hypotheses are the following:

\\ H\_{0,\mathrm{Global}}: H\_{0,\mathrm{Se}}:{d\_{\mathrm{Se}}\leq 0}
\cup H\_{0,\mathrm{Sp}}:{d\_{\mathrm{Sp}}\leq 0}, \\

\\ H\_{1,\mathrm{Global}}: H\_{1,\mathrm{Se}}:{d\_{\mathrm{Se}}\>0} \cap
H\_{1,\mathrm{Sp}}:{d\_{\mathrm{Sp}}\>0}. \\

### Non-inferiority

The objective is to demonstrate that the experimental test is
non-inferior to the comparator test in both sensitivity and specificity,
based on prespecified clinically acceptable margins.

Let \\\Delta\_{\mathrm{Se}}\>0\\ and \\\Delta\_{\mathrm{Sp}}\>0\\ denote
the non-inferiority margins for sensitivity and specificity,
respectively.

\\ H\_{0,\mathrm{Global}}:
H\_{0,\mathrm{Se}}:{d\_{\mathrm{Se}}\leq-\Delta\_{\mathrm{Se}}} \cup
H\_{0,\mathrm{Sp}}:{d\_{\mathrm{Sp}}\leq-\Delta\_{\mathrm{Sp}}} \\

\\ H\_{1,\mathrm{Global}}:
H\_{1,\mathrm{Se}}:{d\_{\mathrm{Se}}\>-\Delta\_{\mathrm{Se}}} \cap
H\_{1,\mathrm{Sp}}:{d\_{\mathrm{Sp}}\>-\Delta\_{\mathrm{Sp}}} \\

For example, a non-inferiority margin of 0.05 represents a maximum
clinically acceptable loss of 5 percentage points.

### Combination of superiority and non-inferiority

Superiority and non-inferiority can also be combined across endpoints.
For example, the objective may be to demonstrate superiority in
sensitivity and non-inferiority in specificity.

The global null and alternative hypotheses are:

\\ H\_{0,\mathrm{Global}}: H\_{0,\mathrm{Se}}:{d\_{\mathrm{Se}}\leq 0}
\cup H\_{0,\mathrm{Sp}}:{d\_{\mathrm{Sp}}\leq -\Delta\_{\mathrm{Sp}}},
\\

\\ H\_{1,\mathrm{Global}}: H\_{1,\mathrm{Se}}:{d\_{\mathrm{Se}}\>0} \cap
H\_{1,\mathrm{Sp}}:{d\_{\mathrm{Sp}}\>-\Delta\_{\mathrm{Sp}}}. \\

In all cases, both endpoint-specific null hypotheses must be rejected
for the study to be considered successful, following the
intersection–union testing (IUT) framework.

## Paired comparative design

Since both diagnostic tests are evaluated in the same participants,
their results may be correlated. Sample size and power calculations must
therefore account for the dependence between the two test results. This
dependence can be specified using discordance probabilities or
correlations.

### Discordance probabilities

Discordance occurs when the two diagnostic tests provide different
results for the same participant. Discordance probabilities are
considered separately for diseased and non-diseased participants.

The possible combinations of test results among **diseased
participants** are:

|                       | Comparator positive | Comparator negative |
|:----------------------|:-------------------:|:-------------------:|
| Experimental Positive |    \\p\_{D11}\\     |  **\\p\_{D10}\\**   |
| Experimental Negative |  **\\p\_{D01}\\**   |    \\p\_{D00}\\     |

The sensitivities of the two tests are:

\\ \mathrm{Se}\_E=p\_{D11}+p\_{D10}, \qquad
\mathrm{Se}\_C=p\_{D11}+p\_{D01}. \\

The discordance probability among diseased participants is the sum of
the two off-diagonal probabilities:

\\ \psi_D=p\_{D10}+p\_{D01}. \\

Similarly, the discordance probability among **non-diseased
participants**, \\\psi\_{ND}\\, is the probability that the two tests
provide different results among **non-diseased participants**.

\\ \psi\_{ND}=p\_{ND10}+p\_{ND01}. \\ In `DxPower`, these probabilities
are specified using `psi.d` and `psi.nd`, respectively.

#### Specifying discordance or correlation

At the planning stage, the discordance probabilities are generally
unknown and must be assumed, just like the expected sensitivities,
specificities and disease prevalence.

Following Stark et al. (2022), the discordance probability \\\psi\\ is
restricted to:

\\ \|p_E-p_C\|\leq\psi\leq p_E+p_C-2p_Ep_C, \\

where \\p_E\\ and \\p_C\\ represent either the sensitivity or
specificity of the experimental and comparator tests. This range
corresponds to non-negative correlations between the two test results.

The function
[`paired_bounds()`](https://dcr-unibe-ch.github.io/DxPower/reference/paired_bounds.md)
allows users to determine the supported ranges of discordance
probabilities and correlations based on the assumed sensitivities and
specificities. For example:

``` r

paired_bounds(
  se.c = 0.81, # expected sensitivity for the comparator
  se.e = 0.90, # expected sensitivity for the experimental
  sp.c = 0.66, # expected specificity for the comparator 
  sp.e = 0.80  # expected specificity for the experimental
)
#>      endpoint psi.min psi.max rho.min   rho.max
#> 1 sensitivity    0.09   0.252       0 0.6882472
#> 2 specificity    0.14   0.404       0 0.6966305
```

For the expected sensitivities and specificities, the discordance
probability can range from 0.09 to 0.252 among diseased participants and
from 0.14 to 0.404 among non-diseased participants.

The lower bound (`psi.min`) corresponds to the maximum supported
correlation (`rho.max`), whereas the upper bound (`psi.max`) corresponds
to a correlation of zero (`rho.min`).

By default, if neither discordance nor correlation is specified in main
function `power.copr.comp.test`, it uses the lower bound: \\
\psi=\|p_E-p_C\| \\ \\ \psi_D=0.09,\qquad \psi\_{ND}=0.14. \\ Users can
specify other values within the reported ranges based on previous
studies, pilot data or clinical expertise.

> **Remark:** The minimum discordance probability represents an
> optimistic planning assumption, as it gives the smallest required
> sample size under the implemented approach. If the discordance
> probabilities are uncertain, different plausible values should be
> investigated.

> **Note:** Alternatively, users can specify assumed correlations
> between the two test results using `rho.d` and `rho.nd` for diseased
> and non-diseased participants, respectively. The helper functions
> [`rho_to_psi()`](https://dcr-unibe-ch.github.io/DxPower/reference/rho_to_psi.md)
> and
> [`psi_to_rho()`](https://dcr-unibe-ch.github.io/DxPower/reference/rho_to_psi.md)
> allow users to convert correlations into discordance probabilities and
> vice versa.

For further details, see the function documentation:

``` r

?rho_to_psi
?psi_to_rho
```

### Examples

#### Example 1: Determining the required sample size

We consider the planning assumptions for a paired comparative diagnostic
accuracy study from Stark et al. (2022).

We assume a disease prevalence of \\\pi\\=47% and aim to demonstrate
superiority in both sensitivity and specificity with an overall power of
80% and a one-sided significance level of 2.5%.

| Planning assumption  | Comparator test | Experimental test |
|:---------------------|:---------------:|:-----------------:|
| Expected sensitivity |      0.81       |       0.90        |
| Expected specificity |      0.66       |       0.80        |

In this example, neither discordance probabilities nor correlations are
specified. Therefore, the minimum discordance probabilities are used by
default.

``` r

ss_paired <- power.copr.comp.test(
  power = 0.80,
  prev = 0.47,
  design = "paired",
  se.c = 0.81,
  se.e = 0.90,
  sp.c = 0.66,
  sp.e = 0.80
)
#> psi.d and rho.d not given: using the lower bound of Stark et al. (2022), psi.d = |p1 - p2| = 0.09. This is the smallest possible discordance and gives the smallest sample size. Larger discordance needs more subjects.
#> psi.nd and rho.nd not given: using the lower bound of Stark et al. (2022), psi.nd = |p1 - p2| = 0.14. This is the smallest possible discordance and gives the smallest sample size. Larger discordance needs more subjects.

ss_paired
#> 
#>      Comparative paired design (sample size calculation)
#>            Score normal approximation (Miettinen) 
#> 
#>               n = 133
#>           n_dis = 62.51
#>        n_nondis = 70.49
#>            prev = 0.47
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8017429
#>        power_se = 0.8061094
#>        power_sp = 0.9945832
#>    target_power = 0.8
#>         type.se = sup
#>         type.sp = sup
#>           psi.d = 0.09
#>          psi.nd = 0.14
#> 
#> NOTE: n is the total sample size.
```

The required total sample size is 133 participants, with an overall
power of 80.17%. This sample size is based on the minimum discordance
probabilities and therefore represents an optimistic planning scenario.

#### Example 2: Evaluating power for a fixed sample size

Using the same planning assumptions as in Example 1, suppose we plan to
include a total of 120 participants. The objective is to determine the
overall power to demonstrate superiority in both sensitivity and
specificity.

Overall power is calculated by specifying N instead of power.

``` r

pwr_paired <- power.copr.comp.test(
  N = 120,
  prev = 0.47,
  design = "paired",
  se.c = 0.81,
  se.e = 0.90,
  sp.c = 0.66,
  sp.e = 0.80
)
#> psi.d and rho.d not given: using the lower bound of Stark et al. (2022), psi.d = |p1 - p2| = 0.09. This is the smallest possible discordance and gives the smallest sample size. Larger discordance needs more subjects.
#> psi.nd and rho.nd not given: using the lower bound of Stark et al. (2022), psi.nd = |p1 - p2| = 0.14. This is the smallest possible discordance and gives the smallest sample size. Larger discordance needs more subjects.

pwr_paired
#> 
#>      Comparative paired design (power calculation)
#>         Score normal approximation (Miettinen) 
#> 
#>               n = 120
#>           n_dis = 56.4
#>        n_nondis = 63.6
#>            prev = 0.47
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.7205724
#>        power_se = 0.7305133
#>        power_sp = 0.9863918
#>         type.se = sup
#>         type.sp = sup
#>           psi.d = 0.09
#>          psi.nd = 0.14
#> 
#> NOTE: n is the total sample size.
```

For a total sample size of 120 participants, the achieved overall power
is 72.06%.

This calculation is particularly useful when the available sample size
is determined by recruitment capacity or other practical constraints.

#### Example 3: Sample size calculation using correlations

Using the same planning assumptions as in Example 1, suppose we assume a
correlation of 0.40 between the two test results among both diseased and
non-diseased participants. We first use
[`paired_bounds()`](https://dcr-unibe-ch.github.io/DxPower/reference/paired_bounds.md)
to check whether the assumed correlations are within the supported
ranges.

``` r


# Check the supported ranges of discordance and correlation
paired_bounds(se.c=0.81, se.e=0.90, sp.c=0.66, sp.e=0.80)
#>      endpoint psi.min psi.max rho.min   rho.max
#> 1 sensitivity    0.09   0.252       0 0.6882472
#> 2 specificity    0.14   0.404       0 0.6966305

# Calculate the required sample size using assumed correlations
ss_paired_rho <- power.copr.comp.test(
  power = 0.80,
  prev = 0.47,
  design = "paired",
  se.c = 0.81,
  se.e = 0.90,
  sp.c = 0.66,
  sp.e = 0.80,
  rho.d = 0.40,
  rho.nd = 0.40
)

ss_paired_rho
#> 
#>      Comparative paired design (sample size calculation)
#>            Score normal approximation (Miettinen) 
#> 
#>               n = 317
#>           n_dis = 148.99
#>        n_nondis = 168.01
#>            prev = 0.47
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8015182
#>        power_se = 0.8247895
#>        power_sp = 0.9717852
#>    target_power = 0.8
#>         type.se = sup
#>         type.sp = sup
#>           psi.d = 0.1578478
#>          psi.nd = 0.2524132
#> 
#> NOTE: n is the total sample size.
```

For an assumed correlation of 0.40 in both disease subgroups, the
required total sample size is 317 participants, with an overall power of
80.15%.

The function internally converts the specified correlations into
discordance probabilities and uses these probabilities for the sample
size calculation. The corresponding discordance probabilities are
returned in the output:

- Diseased participants: 0.158.
- Non-diseased participants: 0.252.

Compared with Example 1, the higher discordance probabilities result in
a larger required sample size, while all other planning assumptions
remain unchanged.

#### Example 4: Sensitivity analysis of discordance probabilities

At the planning stage, the discordance probabilities may be uncertain.
It is therefore useful to investigate how different assumptions affect
the required sample size.

We investigate the required sample size to achieve an overall power of
80% by varying the discordance probability among diseased participants
over its supported range, while keeping the discordance probability
among non-diseased participants fixed at its minimum value.

``` r

# Determine the supported ranges of discordance 
psi_ranges <- paired_bounds(
  se.c = 0.81,
  se.e = 0.90,
  sp.c = 0.66,
  sp.e = 0.80
)

# Select 10 discordance probabilities over the supported range
psi_dis_values <- seq(
  from = psi_ranges$psi.min[1],
  to = psi_ranges$psi.max[1],
  length.out = 10
)

# Fix discordance among non-diseased participants at its minimum
psi_ndis_fixed <- psi_ranges$psi.min[2]

# Calculate the required sample size for each value
sample_sizes <- sapply(psi_dis_values, function(psi) {
  power.copr.comp.test(
    power = 0.80,
    prev = 0.47,
    design = "paired",
    se.c = 0.81,
    se.e = 0.90,
    sp.c = 0.66,
    sp.e = 0.80,
    psi.d = psi,
    psi.nd = psi_ndis_fixed
  )$n
})
```

The relationship between the assumed discordance probability and the
required sample size can also be visualized:

``` r

plot(
  psi_dis_values,
  sample_sizes,
  type = "b",
  pch = 19,
  xlab = "Discordance probability (diseased)",
  ylab = "Required total sample size (80% power)"
)
```

![](comparative_design_files/figure-html/discordance-plot-1.png)

The smallest required sample size is obtained when both discordance
probabilities are at their minimum values, as in Example 1. As the
discordance probability among diseased participants increases, a larger
sample size is required to achieve the same overall power. The same
approach can be used to investigate the effect of the discordance
probability among non-diseased participants.

This example highlights why the default minimum discordance
probabilities represent an optimistic planning assumption and why
different plausible values should be considered when planning a paired
comparative diagnostic accuracy study.

#### Example 5: Determining the required sample size (non-inferiority)

``` r

ss_paired_ni <- power.copr.comp.test(
  power = 0.80,
  prev = 0.47,
  design = "paired",
  se.c = 0.81,
  se.e = 0.90,
  sp.c = 0.66,
  sp.e = 0.80, 
  type.sp="ni", 
  delta.sp = 0.05, 
  psi.d=0.15,
  psi.nd = 0.20
)

ss_paired_ni
#> 
#>      Comparative paired design (sample size calculation)
#>      Score normal approximation (Miettinen / Liu score) 
#> 
#>               n = 282
#>           n_dis = 132.54
#>        n_nondis = 149.46
#>            prev = 0.47
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8005172
#>        power_se = 0.8009649
#>        power_sp = 0.9994411
#>    target_power = 0.8
#>         type.se = sup
#>         type.sp = ni
#>           psi.d = 0.15
#>          psi.nd = 0.2
#> 
#> NOTE: n is the total sample size.
```

## Unpaired comparative design

In an unpaired comparative design, participants are allocated to two
independent groups. One group undergoes the experimental test and the
other undergoes the comparator test. All participants undergo the
reference standard.

The calculations implemented in DxPower assume a 1:1 allocation ratio
(equal sample sizes in both groups) and the same disease prevalence in
both groups.

> **Remark:** In an unpaired design, `N` represents the sample size per
> arm. The total study sample size is therefore \\2N\\.

Unlike the paired design, no assumptions about discordance probabilities
or correlations between the two test results are required.

### Examples

#### Example 1: Determining the required sample size

Suppose we are planning an unpaired comparative diagnostic accuracy
study with the following assumptions: Participants are allocated to the
two groups in a 1:1 ratio.

| Planning assumption  | Comparator test | Experimental test |
|:---------------------|:---------------:|:-----------------:|
| Expected prevalence  |      0.60       |       0.60        |
| Expected sensitivity |      0.75       |       0.85        |
| Expected specificity |      0.65       |       0.75        |

The aim is to demonstrate superiority in both sensitivity and
specificity with an overall power of 80%.

``` r

ss_unpaired <- power.copr.comp.test(
  power = 0.80,
  prev = 0.60, 
  design = "unpaired",
  se.c = 0.75,
  se.e = 0.85,
  sp.c = 0.65,
  sp.e = 0.75
)

ss_unpaired
#> 
#>      Comparative unpaired design (sample size calculation)
#>                    Wald normal approximation 
#> 
#>               n = 909
#>           n_dis = 545.4
#>        n_nondis = 363.6
#>            prev = 0.6
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8003529
#>        power_se = 0.9784401
#>        power_sp = 0.8179886
#>    target_power = 0.8
#>         type.se = sup
#>         type.sp = sup
#>        variance = null
#>           exact = FALSE
#> 
#> NOTE: n is the sample size per arm (1:1 allocation).
```

The required sample size is 909 participants per arm, corresponding to a
total sample size of 1818 participants under a 1:1 allocation ratio. The
study overall power is 80.04%.

#### Example 2: Evaluating power for a fixed sample size

Using the same planning assumptions as in Example 1, suppose we plan to
include 300 participants per arm, corresponding to a total sample size
of 600 participants.

The objective is to determine the overall power to demonstrate
superiority in both sensitivity and specificity. Overall power is
calculated by specifying N instead of power.

``` r

pwr_unpaired <- power.copr.comp.test(
  N=300, # number of participants per arm
  prev = 0.60,
  design = "unpaired",
  se.c = 0.75,
  se.e = 0.85,
  sp.c = 0.65,
  sp.e = 0.75
)

pwr_unpaired
#> 
#>      Comparative unpaired design (power calculation)
#>                 Wald normal approximation 
#> 
#>               n = 300
#>           n_dis = 180
#>        n_nondis = 120
#>            prev = 0.6
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.2173053
#>        power_se = 0.5994645
#>        power_sp = 0.362499
#>         type.se = sup
#>         type.sp = sup
#>        variance = null
#>           exact = FALSE
#> 
#> NOTE: n is the sample size per arm (1:1 allocation).
```

For a sample size of 300 participants per arm, corresponding to a total
of 600 participants, the calculated overall power is 21.73%.

## References

Stark, Maria, Mailin Hesse, Werner Brannath, and Antonia Zapf. 2022.
“Blinded Sample Size Re-Estimation in a Comparative Diagnostic Accuracy
Study.” *BMC Medical Research Methodology* 22 (1): 115.
<https://doi.org/10.1186/s12874-022-01564-2>.

# DxPower

## Introduction

`DxPower` is an R package for planning confirmatory diagnostic accuracy
studies with binary co-primary endpoints (sensitivity and specificity).
It provides tools for sample size determination and power evaluation
under prespecified study assumptions.

This vignette illustrates how to perform and interpret sample size and
power calculations for single-test diagnostic accuracy studies. Further
details on the underlying statistical methodology are provided at the
end. Comparative designs are described in a separate
[`vignette("comparative_design")`](https://dcr-unibe-ch.github.io/DxPower/articles/comparative_design.md).

Load the package into your R session:

``` r

library(DxPower)
```

Detailed function documentation can be accessed using:

``` r

?power.copr.test # single-test design
```

## Single-test design

Consider planning a confirmatory diagnostic accuracy study evaluating an
experimental diagnostic test. All participants will undergo the new
diagnostic test and the reference standard, which is used to determine
their true disease status.

The diagnostic test provides a binary result (positive or negative).

The objective of the study is to demonstrate that the sensitivity (Se)
and specificity (Sp) of the new test exceed prespecified minimum
acceptable values. The study is considered successful only if both null
hypotheses are rejected.

\\ H\_{0,\mathrm{Global}} = H\_{0,\mathrm{Se}} \cup H\_{0,\mathrm{Sp}}.
\\

### Planning Assumptions

The main function for a single-test design is
[`power.copr.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.test.md).

At the planning stage, no data from the planned study are available. The
following study assumptions must be specified through the function
arguments:

| Argument | Description                    |
|----------|--------------------------------|
| `prev`   | Assumed disease prevalence     |
| `se.e`   | Expected sensitivity           |
| `se.min` | Minimum acceptable sensitivity |
| `sp.e`   | Expected specificity           |
| `sp.min` | Minimum acceptable specificity |

Depending on the calculation objective, exactly one of the following
arguments must be specified:

| Argument | Calculation objective                        |
|----------|----------------------------------------------|
| `power`  | Determine the required total sample size     |
| `N`      | Evaluate power for a fixed total sample size |

All probabilities must be entered as proportions rather than
percentages.

The following optional arguments control the statistical calculation:

| Argument | Default | Available options |
|----|----|----|
| `alpha` | `0.025` | Significance level |
| `ci_method` | `"wald"` | `"wald"` or `"logit"` |
| `alternative` | `"one.sided"` | `"one.sided"` or `"two.sided"` |
| `exact` | `FALSE` | Normal approximation or exact binomial power (experimental) |

The `"wald"` method performs the calculation on the original probability
scale using the null variance, whereas the `"logit"` method uses a
logit-transformed normal approximation.The choice of approximation
should be consistent with the statistical analysis planned for the
study.

## Examples

### Example 1: Determining the required sample size

Suppose a diagnostic accuracy study is planned under the following
assumptions:

| Study assumption               | Value |
|--------------------------------|------:|
| Expected disease prevalence    |   50% |
| Expected sensitivity           |   85% |
| Minimum acceptable sensitivity |   70% |
| Expected specificity           |   85% |
| Minimum acceptable specificity |   65% |
| Target overall power           |   80% |
| One-sided significance level   |  2.5% |

The required total sample size can be obtained by specifying the desired
overall power and leaving `N` unspecified.

``` r

ss_joint <- power.copr.test(
  power = 0.80,
  prev = 0.50,
  se.e = 0.85,
  se.min = 0.70,
  sp.e = 0.85,
  sp.min = 0.65
)

ss_joint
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

The function determines the smallest integer total sample size for which
the calculated overall power reaches the desired target.

Under these assumptions, and an assumed disease prevalence of 50%, the
required total sample size is 134 participants, with 67 expected
diseased and 67 expected non-diseased participants. The achieved overall
power is 80.18%, with endpoint-specific powers of 82.20% for sensitivity
and 97.54% for specificity. The endpoint-specific powers do not need to
be equal, provided that their product reaches the target overall power.

### Example 2: Evaluating power for a fixed sample size

Suppose that recruitment constraints limit the study to 122
participants. Using the same planning assumptions as in Example 1, we
now aim to determine the overall power achievable with this sample size.

Instead of specifying the desired power, we now specify the available
total sample size through the argument `N`.

``` r

pwr_fixed <- power.copr.test(
  N = 122,
  prev = 0.50,
  se.e = 0.85,
  se.min = 0.70,
  sp.e = 0.85,
  sp.min = 0.65
)

pwr_fixed
#> 
#>      Single-test design (power calculation)
#>            Wald normal approximation 
#> 
#>               n = 122
#>           n_dis = 61
#>        n_nondis = 61
#>            prev = 0.5
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.7473071
#>        power_se = 0.7780389
#>        power_sp = 0.960501
#>       ci_method = wald
#>           exact = FALSE
#> 
#> NOTE: n is the total sample size.
```

The function returns the power for each endpoint and the overall power
achieved with 122 participants for the assumed prevalence of 50%. The
calculated overall power is 74.73%, with endpoint-specific powers of
77.80% for sensitivity and 96.05% for specificity.

This calculation is particularly useful when the available sample size
is determined by recruitment capacity or other practical constraints.

### Example 3: Comparing the Wald and logit approximations

The same sample size calculation can be performed using the
logit-transformed normal approximation by setting `ci_method = "logit"`.
All other planning assumptions remain unchanged.

``` r

ss_logit <-  power.copr.test(
  power = 0.80,
  prev = 0.50,
  se.e = 0.85,
  se.min = 0.70,
  sp.e = 0.85,
  sp.min = 0.65,
  ci_method = "logit"
)

ss_logit
#> 
#>      Single-test design (sample size calculation)
#>               Logit normal approximation 
#> 
#>               n = 126
#>           n_dis = 63
#>        n_nondis = 63
#>            prev = 0.5
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8005163
#>        power_se = 0.8383192
#>        power_sp = 0.9549063
#>       ci_method = logit
#>           exact = FALSE
#>    target_power = 0.8
#> 
#> NOTE: n is the total sample size.
```

The results obtained using the two approximations can be compared
directly.

``` r

data.frame(
  Method = c("Wald", "Logit"),
  N = c(ss_joint$n, ss_logit$n),
  Power = c(ss_joint$power, ss_logit$power)
)
#>   Method   N     Power
#> 1   Wald 134 0.8018057
#> 2  Logit 126 0.8005163
```

Under the same planning assumptions, the Wald approximation requires 134
participants, whereas the logit approximation requires 126 participants.
Both methods achieve the target overall power of approximately 80%.

Differences in the required sample size arise from the different scales
and variance approximations used in the calculations.

The choice of method should be consistent with the statistical analysis
planned for the study, rather than based solely on the resulting sample
size.

### Example 4: Comparison with the conventional approach

To illustrate the difference between the joint sample size calculation
and the conventional approach, `DxPower` provides the function
[`ss.copr.conv()`](https://dcr-unibe-ch.github.io/DxPower/reference/ss.copr.conv.md).

The conventional approach determines the required sample size separately
for sensitivity and specificity.

The calculation consists of three steps:

1.  Determine the required number of diseased and non-diseased
    individuals for each endpoint using a prespecified endpoint-specific
    power.

2.  Convert each subgroup sample size into a total sample size using the
    assumed disease prevalence.

3.  Select the larger of the two total sample sizes.

By default,
[`ss.copr.conv()`](https://dcr-unibe-ch.github.io/DxPower/reference/ss.copr.conv.md)
distributes the allowed type II error equally between the two endpoints:

\\ \mathrm{Power}\_{\mathrm{endpoint}} = 1 -
\frac{1-\mathrm{Power}\_{\mathrm{target}}}{2}. \\

For a target overall power of 80%, this corresponds to a power of 90%
for each endpoint. Under independence, two endpoint-specific powers of
90% yield an overall power of 81%.

The actual overall power may be substantially higher when one endpoint
requires a larger sample size than the other.

Using the same planning assumptions as in Example 1, the conventional
sample size can be calculated as follows:

``` r

ss_conv <- ss.copr.conv(
  power = 0.80,
  prev = 0.50,
  se.e = 0.85,
  se.min = 0.70,
  sp.e = 0.85,
  sp.min = 0.65
)

ss_conv
#> 
#>                Single-test design (sample size calculation)
#>      Wald normal approximation (conventional per-endpoint sample size) 
#> 
#>               n = 164
#>           n_dis = 82
#>        n_nondis = 82
#>            prev = 0.5
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8948726
#>        power_se = 0.9012398
#>        power_sp = 0.9929351
#>       ci_method = wald
#>           exact = FALSE
#>    target_power = 0.8
#>  power_endpoint = 0.9
#>   N_se_required = 164
#>   N_sp_required = 98
#> 
#> NOTE: n is the total sample size.
```

For an assumed disease prevalence of 50%, achieving 90% power for
sensitivity requires a total sample size of 164 participants, whereas
achieving the same power for specificity requires 98 participants. The
larger of the two is selected, resulting in a final total sample size of
164 participants, with 82 expected diseased and 82 expected non-diseased
participants.

In this example, the total sample size is driven by the sensitivity
requirement, and more non-diseased participants are expected than are
needed to achieve 90% power for specificity.

The achieved power is 90.12% for sensitivity (with 82 expected diseased
participants) and 99.29% for specificity (with 82 expected non-diseased
participants instead of the required 49, i.e. 98 × 0.5). The resulting
overall power is 89.49%, substantially exceeding the target overall
power of 80%.

Depending on the assumed disease prevalence and other planning
assumptions, either sensitivity or specificity may drive the total
sample size.

The conventional and joint approaches can now be compared using the same
study assumptions.

``` r

data.frame(
  Method = c("Joint", "Conventional"),
  N = c(ss_joint$n, ss_conv$n),
  Power_Se = c(ss_joint$power_se,
               ss_conv$power_se),
  Power_Sp = c(ss_joint$power_sp,
               ss_conv$power_sp),
  Overall_power = c(ss_joint$power,
                    ss_conv$power)
)
#>         Method   N  Power_Se  Power_Sp Overall_power
#> 1        Joint 134 0.8220385 0.9753871     0.8018057
#> 2 Conventional 164 0.9012398 0.9929351     0.8948726
```

The joint approach targets the desired overall power directly, whereas
the conventional approach requires each endpoint to achieve a
prespecified power. The conventional approach may therefore require more
participants than necessary to achieve at least the target overall
power.

### Example 5: Sample size for different prevalence

At the planning stage, the disease prevalence is unknown. The required
sample size is therefore determined based on an assumed disease
prevalence.

A sensitivity analysis can be performed by varying the assumed disease
prevalence while keeping all other planning assumptions fixed. This
allows us to investigate how the required total sample size changes with
disease prevalence.

``` r

prev_values <- seq(0.35, 0.70, by = 0.01)

sample_sizes <- sapply(prev_values, function(prev) {
  power.copr.test(
    power = 0.80,
    prev = prev,
    se.e = 0.85,
    se.min = 0.70,
    sp.e = 0.85,
    sp.min = 0.65
  )$n
})
```

``` r

plot(
  prev_values * 100,
  sample_sizes,
  type = "l",
  lwd = 2,
  xlab = "Assumed disease prevalence (%)",
  ylab = "Required total sample size",
  main = "Sample size for 80% overall power"
)
```

![](DxPower_files/figure-html/joint-prev-plot-1.png)

The required total sample size depends on the assumed disease
prevalence. At low disease prevalences, fewer diseased participants are
available to evaluate sensitivity. At high disease prevalences, fewer
non-diseased participants are available to evaluate specificity.

This sensitivity analysis can help assess the impact of uncertainty in
disease prevalence on sample size planning.

### Example 6: Evaluating empirical power

The previous calculations rely on large-sample normal approximations.

The function
[`power.copr.emp()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.emp.md)
provides a Monte Carlo estimate of power by repeatedly simulating
diagnostic test results under the specified study assumptions.

Unlike
[`power.copr.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.test.md),
this function requires integer numbers of diseased and non-diseased
individuals rather than a total sample size and disease prevalence.

We use the sample size obtained from the joint approach in Example 1.

``` r

n_dis <- round(ss_joint$n * ss_joint$prev)
n_nondis <- ss_joint$n - n_dis

set.seed(123)

pwr_emp <- power.copr.emp(
  n_dis = n_dis,
  n_nondis = n_nondis,
  se.e = 0.85,
  se.min = 0.70,
  sp.e = 0.85,
  sp.min = 0.65,
  n_sim = 10000
)

pwr_emp
#> overall      se      sp 
#>  0.7780  0.8080  0.9629
```

The function returns three quantities:

- `overall`: proportion of simulated studies in which both null
  hypotheses are rejected.
- `se`: proportion in which the sensitivity null hypothesis is rejected.
- `sp`: proportion in which the specificity null hypothesis is rejected.

The empirical power can be compared with the power obtained using the
normal approximation.

``` r

data.frame(
  Endpoint = c("Sensitivity", "Specificity",
               "Overall"),
  Asymptotic = c(ss_joint$power_se,
                 ss_joint$power_sp,
                 ss_joint$power),
  Empirical = unname(
    pwr_emp[c("se", "sp", "overall")]
  )
)
#>      Endpoint Asymptotic Empirical
#> 1 Sensitivity  0.8220385    0.8080
#> 2 Specificity  0.9753871    0.9629
#> 3     Overall  0.8018057    0.7780
```

Differences may arise from the normal approximation, the integer
subgroup sizes, the discreteness of the binomial distribution, and Monte
Carlo variability.

Increasing `n_sim` reduces Monte Carlo variability. Using
[`set.seed()`](https://rdrr.io/r/base/Random.html) ensures
reproducibility.

The simulation assumes fixed numbers of diseased and non-diseased
individuals and does not simulate random variation in disease
prevalence.

## Statistical framework

`DxPower` considers confirmatory diagnostic accuracy studies in which
the diagnostic test provides a binary result (positive or negative). The
disease status of each participant is determined using a reference
standard.

> **Remark: Diagnostic cut-off**
>
> For continuous diagnostic markers, the diagnostic cut-off used to
> classify individuals as test-positive or test-negative is assumed to
> have been established prior to the confirmatory study. The objective
> is therefore to confirm the diagnostic performance of the test at a
> prespecified cut-off.

### Sensitivity and Specificity

Diagnostic performance is evaluated using two co-primary endpoints:

- **Sensitivity:** the probability of a positive test result among
  diseased individuals.
- **Specificity:** the probability of a negative test result among
  non-diseased individuals.

The diagnostic test results can be summarised in a classification table:

|  | Diseased | Non-diseased |
|----|----|----|
| **Test Positive** | True positive (\\\small TP\\) | False positive (\\\small FP\\) |
| **Test Negative** | False negative (\\\small FN\\) | True negative (\\\small TN\\) |
| Total | \\\small{n_D = TP + FN}\\ | \\\small{n\_{ND} = TN + FP}\\ |

Sensitivity and specificity are estimated as:

\\ \widehat{\mathrm{Se}} = \frac{TP}{n_D} = \frac{TP}{TP+FN}, \qquad
\widehat{\mathrm{Sp}} = \frac{TN}{n\_{ND}} = \frac{TN}{TN+FP}. \\

### Co-primary endpoints and intersection-union testing

When sensitivity and specificity are considered co-primary endpoints,
both endpoints must meet their respective statistical success criteria
for the study to be considered successful.

Let \\H\_{0,\mathrm{Se}}\\ and \\H\_{0,\mathrm{Sp}}\\ denote the
endpoint-specific null hypotheses and \\H\_{1,\mathrm{Se}}\\ and
\\H\_{1,\mathrm{Sp}}\\ the corresponding alternative hypotheses.

The global null and alternative hypotheses are defined as:

\\ H\_{0,\mathrm{Global}} = H\_{0,\mathrm{Se}} \cup H\_{0,\mathrm{Sp}},
\\

\\ H\_{1,\mathrm{Global}} = H\_{1,\mathrm{Se}} \cap H\_{1,\mathrm{Sp}}.
\\

The global null hypothesis is rejected only if both endpoint-specific
null hypotheses are rejected. This follows an intersection–union testing
(IUT) framework.

No multiplicity adjustment is required for the joint claim, provided
that each endpoint-specific test controls the Type I error rate at level
\\\alpha\\. However, the requirement to reject both null hypotheses has
implications for overall power and must therefore be accounted for in
sample size planning (EMA 2009; FDA 2022).

### Overall power and disease prevalence

Overall power is the probability of rejecting both endpoint-specific
null hypotheses under the specified alternative hypotheses.

Sensitivity and specificity are evaluated in separate subpopulations of
diseased and non-diseased individuals, respectively.

Assuming independence of the endpoint-specific tests, overall power is
the product of the endpoint-specific powers (Stark and Zapf 2020; Stark
et al. 2022):

\\ \mathrm{Power}\_{\mathrm{overall}} = \mathrm{Power}\_{\mathrm{Se}}
\times \mathrm{Power}\_{\mathrm{Sp}}. \\

Equivalently, in terms of Type II error probabilities:

\\ 1-\beta\_{\mathrm{overall}} = (1-\beta\_{\mathrm{Se}})
(1-\beta\_{\mathrm{Sp}}). \\

The power of the sensitivity test depends on the number of diseased
participants (\\n_D\\), whereas the power of the specificity test
depends on the number of non-diseased participants (\\n\_{ND}\\).

In a confirmatory diagnostic accuracy study in which disease status is
unknown at enrolment, the subgroup sizes are not fixed in advance. For a
total sample size \\N\\ and an assumed disease prevalence \\\pi\\, the
expected subgroup sizes are:

\\ E(n_D) = N\pi, \qquad E(n\_{ND}) = N(1-\pi). \\

For the asymptotic approach implemented in this package, the
endpoint-specific powers are calculated using these expected subgroup
sizes. Overall power is therefore approximated as:

\\ \mathrm{Power}\_{\mathrm{overall}}(N,\pi) \approx
\mathrm{Power}\_{\mathrm{Se}}(N\pi) \times
\mathrm{Power}\_{\mathrm{Sp}}(N(1-\pi)). \\

This approximation does not account for random variation in the subgroup
sizes. For the same total sample size, different disease prevalences may
result in different endpoint-specific powers and, consequently,
different overall power.

### Sample size determination

In the conventional three-step approach to sample size calculation
described by Stark and Zapf (2020), the required numbers of diseased and
non-diseased participants are calculated separately based on
prespecified endpoint-specific powers. Disease prevalence is then used
to calculate the corresponding total sample size for each endpoint, and
the larger of the two is selected. Depending on disease prevalence, one
endpoint may drive the total sample size, while the other achieves a
higher power than initially specified. This may lead to an overpowered
study, particularly at low or high disease prevalence (see Example 4).

To avoid unnecessarily large sample sizes, (Stark and Zapf 2020)
proposed an optimal sample size calculation based on the target overall
power. Following this methodological framework, this package allows the
endpoint-specific powers to differ depending on disease prevalence and
the other planning assumptions.

For a given disease prevalence \\\pi\\ (and other study assumption), the
objective is to identify the smallest integer total sample size \\N\\
for which the calculated overall power achieves the target overall power
\\1-\beta\_{\mathrm{target}}\\:

\\ N^\* = \min \left\\ N \in \mathbb{N} :
\mathrm{Power}\_{\mathrm{overall}}(N,\pi) \geq
1-\beta\_{\mathrm{target}} \right\\. \\

For the asymptotic approach, rather than solving the balancing equation
proposed by Stark and Zapf (2020), the required sample size is
determined directly using a bisection search. This procedure assumes
that the calculated overall power is non-decreasing with sample size.

## References

EMA. 2009. *Guideline on Clinical Evaluation of Diagnostic Agents*.
Scientific Guideline CPMP/EWP/1119/98/Rev. 1. European Medicines Agency.
<https://www.ema.europa.eu/en/documents/scientific-guideline/guideline-clinical-evaluation-diagnostic-agents-revision-1_en.pdf>.

FDA. 2022. *Multiple Endpoints in Clinical Trials*. Guidance for
Industry. U.S. Food and Drug Administration.
<https://www.fda.gov/media/162416/download>.

Stark, Maria, Mailin Hesse, Werner Brannath, and Antonia Zapf. 2022.
“Blinded Sample Size Re-Estimation in a Comparative Diagnostic Accuracy
Study.” *BMC Medical Research Methodology* 22 (1): 115.
<https://doi.org/10.1186/s12874-022-01564-2>.

Stark, Maria, and Antonia Zapf. 2020. “Sample Size Calculation and
Re-Estimation Based on the Prevalence in a Single-Arm Confirmatory
Diagnostic Accuracy Study.” *Statistical Methods in Medical Research* 29
(10): 2958–71. <https://doi.org/10.1177/0962280220913588>.

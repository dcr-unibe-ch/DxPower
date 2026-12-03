# DxPower

## Introduction

`DxPower` in an R package for planning confirmatory diagnostic accuracy
studies with binary co-primary endpoints (sensitivity and specificity).
It provides tools for sample size determination and power evaluation
under prespecified study assumptions.

This vignette illustrates how to perform and interpret sample size and
power calculations for single-test diagnostic accuracy studies. Further
details on the underlying statistical methodology are provided at the
end. Comparative designs are described in a separate vignette,
*Comparative Diagnostic Accuracy Studies*.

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

# Accessing individual results
ss_joint$n # Required total sample size
#> [1] 134
ss_joint$n_dis # Expected number of diseased individuals
#> [1] 67
ss_joint$n_nondis  # Expected number of non-diseased individuals
#> [1] 67
ss_joint$power # Achieved overall power
#> [1] 0.8018057
ss_joint$power_se # individual power for sensitivity
#> [1] 0.8220385
ss_joint$power_sp # individual power for specificity
#> [1] 0.9753871
ss_joint$power_se*ss_joint$power_sp # product of the endpoint-specific powers = overall power
#> [1] 0.8018057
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


#Accessing individual results
pwr_fixed$n
#> [1] 122
pwr_fixed$power
#> [1] 0.7473071
pwr_fixed$power_se
#> [1] 0.7780389
pwr_fixed$power_sp
#> [1] 0.960501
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

ss_logit <- update <- power.copr.test(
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


# Required endpoint-specific power
ss_conv$power_endpoint
#> [1] 0.9

# Required total sample size for each endpoint
ss_conv$N_se_required
#> [1] 164
ss_conv$N_sp_required
#> [1] 98
# Final total sample size
ss_conv$n # max(N_se_required, N_sp_required)
#> [1] 164
# Expected subgroup sizes
ss_conv$n_dis    # n * prev
#> [1] 82
ss_conv$n_nondis # n * (1 - prev)
#> [1] 82
# Achieved endpoint-specific and overall powers
ss_conv$power_se
#> [1] 0.9012398
ss_conv$power_sp
#> [1] 0.9929351
ss_conv$power
#> [1] 0.8948726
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

#### Changing the endpoint-specific power

The argument `power_endpoint` allows users to specify an alternative
endpoint-specific power.

Under independence, this value must be at least the square root of the
target overall power.

``` r

ss_conv_sqrt <- ss.copr.conv(
  power = 0.80,
  prev = 0.50,
  se.e = 0.85,
  se.min = 0.70,
  sp.e = 0.85,
  sp.min = 0.65,
  power_endpoint = sqrt(0.80)
)

ss_conv_sqrt
#> 
#>                Single-test design (sample size calculation)
#>      Wald normal approximation (conventional per-endpoint sample size) 
#> 
#>               n = 162
#>           n_dis = 81
#>        n_nondis = 81
#>            prev = 0.5
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8902265
#>        power_se = 0.8971327
#>        power_sp = 0.9923019
#>       ci_method = wald
#>           exact = FALSE
#>    target_power = 0.8
#>  power_endpoint = 0.8944272
#>   N_se_required = 162
#>   N_sp_required = 96
#> 
#> NOTE: n is the total sample size.
```

Using this endpoint-specific power reduces the required total sample
size from 164 to 162 participants, with an overall power of 89.02%.

However, the required sample size is still larger than that obtained
using the joint approach, because the conventional approach still
requires both endpoints to achieve a prespecified power.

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

### Additional functionality: Exact binomial power (experimental)

As an alternative to the normal approximation,
[`power.copr.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.test.md)
provides an experimental option for sample size and power calculations
based on exact binomial rejection probabilities for the selected Wald or
logit test.

Using the same planning assumptions as in Example 1, the required sample
size can be calculated by setting `exact = TRUE`.

``` r

ss_exact <- power.copr.test(
  power=0.80,
  prev = 0.50,
  se.e = 0.85,
  se.min = 0.70,
  sp.e = 0.85,
  sp.min = 0.65,
  exact = TRUE
)

ss_exact
#> 
#>      Single-test design (sample size calculation)
#>               Exact binomial (Wald test) 
#> 
#>               n = 127
#>           n_dis = 64
#>        n_nondis = 63
#>            prev = 0.5
#>       sig.level = 0.025
#>     alternative = one.sided
#>           power = 0.8086395
#>        power_se = 0.8453181
#>        power_sp = 0.9566096
#>       ci_method = wald
#>           exact = TRUE
#>    target_power = 0.8
#>      exact_rule = first
#> 
#> NOTE: n is the total sample size.
```

Unlike the normal approximation, exact binomial power does not
necessarily increase with the total sample size due to the discrete
nature of the binomial distribution.

For sample size determination, the argument `exact_rule` controls how
the sample size is selected:

- `"first"` (default): selects the first sample size reaching the target
  within the search.
- `"stays_above"`: aims to identify a sample size beyond which power
  remains above the target within the evaluated search range.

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

\\ \mathrm{Power}{\mathrm{overall}} = \mathrm{Power}{\mathrm{Se}} \times
\mathrm{Power}\_{\mathrm{Sp}}. \\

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

\\ \mathrm{Power}{\mathrm{overall}}(N,\pi) \approx
\mathrm{Power}{\mathrm{Se}}(N\pi) \times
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

To avoid unnecessarily large sample sizes, (Stark and Zapf 2020; Stark
et al. 2022) proposed an optimal sample size calculation based on the
target overall power. Following this methodological framework, this
package allows the endpoint-specific powers to differ depending on
disease prevalence and the other planning assumptions.

For a given disease prevalence \\\pi\\ (and othe study assumption), the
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

### Supported study designs

The choice of study design depends on whether the objective is to
evaluate a single diagnostic test against fixed performance thresholds
or to compare two diagnostic tests.

`DxPower` supports two main types of confirmatory diagnostic accuracy
studies:

- **Single-test design:** the objective is to demonstrate that the
  sensitivity and specificity of a diagnostic test exceed prespecified
  minimum acceptable values.

- **Comparative design:** the objective is to compare the sensitivity
  and specificity of an experimental diagnostic test with those of a
  comparator test. Two designs are supported:

  - **Unpaired design:** each participant undergoes either the
    experimental or the comparator test.

  - **Paired design:** each participant undergoes both diagnostic tests.

In all designs, participants undergo the reference standard to determine
their true disease status.

| Study design | Main function |
|----|----|
| Single-test | [`power.copr.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.test.md) |
| Unpaired comparative | `power.copr.comp.test(..., design = "unpaired")` |
| Paired comparative | `power.copr.comp.test(..., design = "paired")` |

The general statistical framework applies to all supported study
designs. However, the formulation of the endpoint-specific hypotheses
and the calculation of endpoint-specific power depend on the study
design.

## Using DxPower

### Sample size calculation

`power.copr.test(power = ...)` computes the required total sample size
for a single-test design with co-primary endpoints, given the target
overall power, assumed true disease prevalence (\\\pi\\), and expected
sensitivity and specificity.

For single-test designs, N represents the total sample size.

### Power calculation

`power.copr.test(N = ...)` computes the achieved overall power for a
single-test design with co-primary endpoints, given a fixed total sample
size, assumed true disease prevalence (\\\pi\\) and expected sensitivity
and specificity.

**Remark**  
By default (`exact = FALSE`), sample size determination and power
evaluation rely on the same asymptotic normal approximation framework,
ensuring mathematical consistency. With `exact = TRUE`, power is
calculated using exact binomial rejection probability instead. Because
exact power may not increase monotonically with the sample size \\N\\
(it is more a sawtooth function of \\N\\), the required sample size is
founded by scanning over integer values of \\N\\. The `exact_rule`
argument selects either the smallest \\N\\ reaching the target power
(`"first"`) or the smallest \\N\\ from which the power stays at or above
the target (`"stays_above"`).

### Comparative designs

[`power.copr.comp.test()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.test.md)
calculates sample size or overall power when comparing an experimental
test with a comparator test. Superiority and non-inferiority hypotheses,
or combinations of both, are supported for sensitivity and specificity
(`type.se`, `type.sp`, margins `delta.se`, `delta.sp`).

- `design = "unpaired"`: participants are allocated to one of the two
  tests, assuming a fixed 1:1 allocation. The variance estimator under
  the null is set by `variance` (`"null"`, `"pooled"` or `"unpooled"`).
- `design = "paired"`: all participants receive both tests. The
  discordance probabilities `psi.d` and `psi.nd` must be given (if not
  given the function has by default the minimum supported discordance
  probabilities values available see ? help function). Superiority uses
  the Miettinen-based formula, while non-inferiority uses the Liu score
  method.

The default significance level `alpha` is one-sided (default 0.025) as
for the single-test design. The overall power is again the product of
the two endpoint-specific powers.

### Conventional sample size

[`ss.copr.conv()`](https://dcr-unibe-ch.github.io/DxPower/reference/ss.copr.conv.md)
implements the conventional three-step approach of Stark et al. (2022).
It calculates the number of diseased subjects needed for the sensitivity
and the number of non-diseased subjects needed for the specificity, each
based on a predefined endpoint-specific power (i.e., generally above the
target power). By default, the endpoint-specific power is set to 1 -
(1 - power) / 2. These required numbers are adjusted for disease
prevalence (i.e. divided by the prevalence and by one minus the
prevalence, respectively), and the larger (maximum) resulting total
sample size is selected. The endpoint with the smaller sample size
generally achieves higher power than its predefined target, so the
overall power is typically above the desired target.

### Empirical (simulated) power

[`power.copr.emp()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.emp.md)
and
[`power.copr.comp.emp()`](https://dcr-unibe-ch.github.io/DxPower/reference/power.copr.comp.emp.md)
give vectorised Monte Carlo estimates of overall power for the
single-test and the unpaired comparative design. They are used to check
the analytic results. The two functions are not interchangeable because
the unpaired comparative design also accounts for the estimated accuracy
of the comparator test.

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

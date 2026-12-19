# The flipscores package [![flipscores website](reference/figures/logo.png)](https://livioivil.github.io/flipscores/)

[On CRAN
version](http://cran.r-project.org/web/packages/flipscores/index.md)

------------------------------------------------------------------------

## Set up

To **install** this github version type (in R):

``` R
##if devtools is not installed yet: 
## install.packages("devtools") 
library(devtools)
install_github("livioivil/flipscores")
```

## References

J Hemerik, JJ Goeman and L Finos (2019) Robust testing in generalized
linear models by sign-flipping score contributions. Journal of the Royal
Statistical Society Series B: Statistical Methodology, Volume 82, Issue
3, July 2020, Pages 841–864.  
<https://doi.org/10.1111/rssb.12369>

De Santis, R., Goeman, J. J., Hemerik, J., Davenport, S., & Finos, L.
(2025). Inference in Generalized Linear Models with Robustness to
Misspecified Variances. Journal of the American Statistical Association,
1–10. <https://doi.org/10.1080/01621459.2025.2491775>

De Santis, R., Goeman, J. J., Davenport, S., Hemerik, J., & Finos, L.
(2025) Permutation-based multiple testing when fitting many generalized
linear models Electronic Journal of Statistics 19 (2), 3317-3332
<https://doi.org/10.1214/25-EJS2409>

## Examples

The examples below run in order and use simulated data. Seeds and shared
sign flips make the results reproducible. We use 999 flips to keep the
examples quick; the default is 5000.

### Fit a GLM and test its coefficients

[`flipscores()`](https://livioivil.github.io/flipscores/reference/flipscores.md)
fits a GLM and tests its coefficients by sign-flipping score
contributions. [`summary()`](https://rdrr.io/r/base/summary.html)
reports estimates, scores and p-values.

``` r

library(flipscores)
set.seed(1)

n <- 90
dt <- data.frame(
  X = rnorm(n),
  Z = factor(rep(c("Control", "Low", "High"), each = n / 3),
             levels = c("Control", "Low", "High"))
)
eta <- 0.3 + 0.4 * dt$X + 0.3 * (dt$Z == "High")
dt$Y <- rpois(n, lambda = exp(eta))

flips <- make_flips(n_obs = n, n_flips = 999,
                    obs_names = rownames(dt))
mod <- flipscores(Y ~ Z + X, data = dt, family = poisson(),
                  flips = flips, x = TRUE)
summary(mod)
#> 
#> Call:
#> flipscores(formula = Y ~ Z + X, family = "poisson(link='log')", 
#>     data = dt, flips = flips, x = TRUE)
#> 
#> Coefficients:
#>             estimate   score      se       z    pcor     p
#> (Intercept)   0.1521  5.2495  5.6673  0.9263  0.1037 0.355
#> ZLow          0.1972  4.2736  4.6635  0.9164  0.1056 0.327
#> ZHigh         0.3658  8.7079  4.9127  1.7725  0.2018 0.058
#> X             0.4440 50.4787 10.6421  4.7433  0.4699 0.001
#> 
#> (Dispersion parameter for poisson family taken to be 1)
#> 
#>     Null deviance: 108.297  on 89  degrees of freedom
#> Residual deviance:  82.096  on 86  degrees of freedom
#> AIC: 271.84
#> 
#> Number of Fisher Scoring iterations: 5

# Test only X, with a one-sided alternative
mod_x <- flipscores(Y ~ Z + X, data = dt, family = poisson(),
                    tested_coeffs = "X", alternative = "greater",
                    flips = flips)
summary(mod_x)
#> 
#> Call:
#> flipscores(formula = Y ~ Z + X, family = "poisson(link='log')", 
#>     data = dt, alternative = "greater", tested_coeffs = "X", 
#>     flips = flips)
#> 
#> Coefficients:
#>             estimate   score      se       z    pcor     p
#> (Intercept)   0.1521      NA      NA      NA      NA    NA
#> ZLow          0.1972      NA      NA      NA      NA    NA
#> ZHigh         0.3658      NA      NA      NA      NA    NA
#> X             0.4440 50.4787 10.6421  4.7433  0.4699 0.001
#> 
#> (Dispersion parameter for poisson family taken to be 1)
#> 
#>     Null deviance: 108.297  on 89  degrees of freedom
#> Residual deviance:  82.096  on 86  degrees of freedom
#> AIC: 271.84
#> 
#> Number of Fisher Scoring iterations: 5
```

Use the coefficient names from `names(coef(mod))` in `tested_coeffs` (or
`to_be_tested`). For example, the factor `Z` has coefficients `ZLow` and
`ZHigh`.

### ANOVA and model updates

[`anova()`](https://rdrr.io/r/stats/anova.html) tests whole terms,
including factors with several coefficients, or compares two nested
models. [`update()`](https://rdrr.io/r/stats/update.html) refits a model
after a formula change.
[`confint()`](https://rdrr.io/r/stats/confint.html) obtains confidence
intervals by inverting score tests.

``` r

anova(mod)
#> Analysis of Deviance Table (Type III test)
#> 
#> Model: poisson, link: log
#> 
#> Inference is provided by FlipScores approach (999 sign flips).
#> 
#> Model: Y ~ Z + X
#>   Ncoeff Mahalanobis        p
#> Z      2      3.7474 0.166166
#> X      1      0.0931 0.001001

mod0 <- update(mod, formula = . ~ . - X)
set.seed(2)
anova(mod0, mod, n_flips = 999)
#> Analysis of Deviance Table (Type III test)
#> 
#> Model: poisson, link: log
#> 
#> Inference is provided by FlipScores approach (999 sign flips).
#> 
#> Model 1: Y ~ Z
#> Model 2: Y ~ Z + X
#>                    Ncoeff Mahalanobis        p
#> Model 2 vs Model 1      1    0.092195 0.002002
```

### Combining coefficient tests

[`combine_contrasts()`](https://livioivil.github.io/flipscores/reference/combine_tests.md)
combines the coefficients of each model term using the Mahalanobis
statistic, giving ANOVA-like tests.
[`combine_tests()`](https://livioivil.github.io/flipscores/reference/combine_tests.md)
can combine a chosen set of coefficients or all selected coefficients
together. The examples reuse `mod` and its flips, excluding the
intercept.

``` r

term_tests <- flipscores(list(counts = mod),
                         tested_coeffs = c("ZLow", "ZHigh", "X"),
                         flips = flips)

# Tests for Z and X, matching anova(mod)
summary(combine_contrasts(term_tests))
#>      model coefficient        stat ntests       S        p
#> 1 counts.1           Z Mahalanobis      2 3.74743 0.166166
#> 2 counts.2           X Mahalanobis      1 0.09311 0.001001

# Tests for Z and X using Fisher's combination
summary(combine_contrasts(term_tests, comb_funct = "Fisher"))
#>      model coefficient   stat ntests     S        p
#> 1 counts.1           Z Fisher      2 3.963 0.104104
#> 2 counts.2           X Fisher      1 6.907 0.001001

# Test Z alone by combining its two coefficient tests
summary(combine_tests(term_tests, comb_funct = "Mahalanobis",
                       by_list = list(Z = c("counts.ZLow", "counts.ZHigh"))))
#>   model coefficient        stat ntests     S      p
#> 1     Z        many Mahalanobis      2 3.747 0.1662

# Overall test of Z and X using maxT
summary(combine_tests(term_tests, comb_funct = "maxT"))
#>     model coefficient stat ntests     S        p
#> 1 overall        many maxT      3 4.743 0.001001
```

### Confidence intervals

``` r

# Reuse the same flips for the confidence interval
confint(mod, parm = "X", level = 0.95, flips = flips)
#>       2.5 %    97.5 %
#> X 0.2088802 0.6812313
```

### Binomial and negative binomial models

Standard GLM families are supported, along with `family = "negbinom"`
for negative binomial regression.

``` r

set.seed(3)
dt$Ybin <- rbinom(n, size = 1, prob = plogis(eta - 0.5))
dt$Ynb <- rnbinom(n, mu = exp(eta), size = 3)

binary <- flipscores(Ybin ~ Z + X, data = dt, family = binomial(),
                     flips = flips)
summary(binary)
#> 
#> Call:
#> flipscores(formula = Ybin ~ Z + X, family = "binomial(link='logit')", 
#>     data = dt, flips = flips)
#> 
#> Coefficients:
#>              estimate     score        se         z      pcor     p
#> (Intercept) -0.028445 -0.207997  2.704225 -0.076916 -0.008113 0.944
#> ZLow        -0.874827 -3.043548  1.881955 -1.617227 -0.170650 0.124
#> ZHigh        0.129890  0.475813  1.914264  0.248562  0.026218 0.812
#> X            0.325973  5.335452  4.086607  1.305595  0.137622 0.212
#> 
#> (Dispersion parameter for binomial family taken to be 1)
#> 
#>     Null deviance: 123.65  on 89  degrees of freedom
#> Residual deviance: 117.97  on 86  degrees of freedom
#> AIC: 125.97
#> 
#> Number of Fisher Scoring iterations: 4

negative_binomial <- flipscores(Ynb ~ Z + X, data = dt,
                                family = "negbinom",
                                flips = flips)
summary(negative_binomial)
#> 
#> Call:
#> flipscores(formula = Ynb ~ Z + X, family = "Negative Binomial(3.5779)(link='log')", 
#>     data = dt, flips = flips)
#> 
#> Coefficients:
#>             estimate    score       se        z     pcor     p
#> (Intercept) -0.19108 -4.20267  4.84317 -0.86775 -0.09303 0.336
#> ZLow         0.51933  6.69695  3.74211  1.78962  0.19187 0.068
#> ZHigh        0.84407 10.91361  3.90549  2.79443  0.29959 0.007
#> X            0.58949 32.65189  7.68599  4.24823  0.45546 0.001
#> 
#> (Dispersion parameter for Negative Binomial(3.5779) family taken to be 1.053374)
#> 
#>     Null deviance: 138.702  on 89  degrees of freedom
#> Residual deviance:  99.197  on 86  degrees of freedom
#> AIC: 297.2
#> 
#> Number of Fisher Scoring iterations: 1
```

### Linear models with one or more responses

[`flipscores_lm()`](https://livioivil.github.io/flipscores/reference/flipscores_lm.md)
provides a dedicated implementation for Gaussian models with an identity
link. Use `tested_coeffs` to select coefficients and
[`cbind()`](https://rdrr.io/r/base/cbind.html) to analyze several
responses together.

``` r

set.seed(4)
dt$Y1 <- dt$X + 0.5 * (dt$Z == "High") +
  rnorm(n, sd = 0.5 + abs(dt$X))
dt$Y2 <- 0.5 * dt$X + rnorm(n)

linear <- flipscores_lm(Y1 ~ Z + X, data = dt,
                        tested_coeffs = "X", flips = flips)
summary(linear)
#> Flip-score Linear Model
#> Call: flipscores_lm(formula = Y1 ~ Z + X, data = dt, tested_coeffs = "X", 
#>     flips = flips)
#> score_type = Standardized, n_flips = , alternative = two.sided
#> 
#>  response coefficient score p.values
#>        Y1           X 55.03 0.001001

linear_multi <- flipscores_lm(cbind(Y1, Y2) ~ Z + X, data = dt,
                              tested_coeffs = "X", flips = flips)
summary(linear_multi)
#> Flip-score Linear Model
#> Call: flipscores_lm(formula = cbind(Y1, Y2) ~ Z + X, data = dt, tested_coeffs = "X", 
#>     flips = flips)
#> score_type = Standardized, n_flips = , alternative = two.sided
#> 
#>  response coefficient score p.values
#>        Y1           X 55.03 0.001001
#>        Y2           X 38.55 0.001001
```

### Joint tests across models or responses

Pass a named list of fitted GLMs to
[`flipscores()`](https://livioivil.github.io/flipscores/reference/flipscores.md)
to test several models with synchronized flips. The models may use
different response families. The result has class `jfs`;
[`summary()`](https://rdrr.io/r/base/summary.html) extracts its summary
table.

``` r

models <- list(
  counts = glm(Y ~ Z + X, data = dt, family = poisson()),
  binary = glm(Ybin ~ Z + X, data = dt, family = binomial())
)
joint <- flipscores(models, tested_coeffs = c("X", "ZLow", "ZHigh"),
                     flips = flips)
summary(joint)
#>    model response coefficient estimate   score     se       z     pcor        p
#> 1 counts        Y        ZLow   0.1972  4.2736  4.664  0.9164  0.10562 0.327327
#> 2 counts        Y       ZHigh   0.3658  8.7079  4.913  1.7725  0.20182 0.058058
#> 3 counts        Y           X   0.4440 50.4787 10.642  4.7433  0.46993 0.001001
#> 4 binary     Ybin        ZLow  -0.8748 -3.0435  1.882 -1.6172 -0.17065 0.124124
#> 5 binary     Ybin       ZHigh   0.1299  0.4758  1.914  0.2486  0.02622 0.811812
#> 6 binary     Ybin           X   0.3260  5.3355  4.087  1.3056  0.13762 0.212212
```

For models sharing a family, supply a list of formulas or a matrix
response.

``` r

joint_formulas <- flipscores(
  list(first = Y1 ~ Z + X, second = Y2 ~ Z + X),
  data = dt, family = gaussian(), tested_coeffs = "X", flips = flips
)
summary(joint_formulas)
#>    model response coefficient estimate score     se     z   pcor        p
#> 1  first       Y1           X   0.7877 55.03 10.725 5.131 0.5501 0.001001
#> 2 second       Y2           X   0.5518 38.55  9.556 4.034 0.4325 0.001001

joint_response <- flipscores(cbind(Y1, Y2) ~ Z + X, data = dt,
                              family = gaussian(), tested_coeffs = "X",
                              flips = flips)
summary(joint_response)
#>   model response coefficient estimate score     se     z   pcor        p
#> 1  mod1       Y1           X   0.7877 55.03 10.725 5.131 0.5501 0.001001
#> 2  mod2       Y2           X   0.5518 38.55  9.556 4.034 0.4325 0.001001
```

### Multiple testing and combined hypotheses

After [`library(flipscores)`](https://livioivil.github.io/flipscores/),
[`p.adjust()`](https://livioivil.github.io/flipscores/reference/jfs-methods.md)
dispatches on the input class. For flip-score results it adds adjusted
p-values to the result’s summary table, using `maxT` by default. The
`maxT` and `minP` methods use the synchronized flip distribution.
Numeric vectors are passed to
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html), using
Holm’s correction by default.

``` r

adjusted <- p.adjust(joint, method = "maxT")
summary(adjusted)
#>    model response coefficient estimate   score     se       z     pcor        p
#> 1 counts        Y        ZLow   0.1972  4.2736  4.664  0.9164  0.10562 0.327327
#> 2 counts        Y       ZHigh   0.3658  8.7079  4.913  1.7725  0.20182 0.058058
#> 3 counts        Y           X   0.4440 50.4787 10.642  4.7433  0.46993 0.001001
#> 4 binary     Ybin        ZLow  -0.8748 -3.0435  1.882 -1.6172 -0.17065 0.124124
#> 5 binary     Ybin       ZHigh   0.1299  0.4758  1.914  0.2486  0.02622 0.811812
#> 6 binary     Ybin           X   0.3260  5.3355  4.087  1.3056  0.13762 0.212212
#>      p.adj
#> 1 0.002002
#> 2 0.599600
#> 3 0.299299
#> 4 0.499499
#> 5 0.399399
#> 6 0.899900

adjusted_minp <- p.adjust(joint, method = "minP")
summary(adjusted_minp)
#>    model response coefficient estimate   score     se       z     pcor        p
#> 1 counts        Y        ZLow   0.1972  4.2736  4.664  0.9164  0.10562 0.327327
#> 2 counts        Y       ZHigh   0.3658  8.7079  4.913  1.7725  0.20182 0.058058
#> 3 counts        Y           X   0.4440 50.4787 10.642  4.7433  0.46993 0.001001
#> 4 binary     Ybin        ZLow  -0.8748 -3.0435  1.882 -1.6172 -0.17065 0.124124
#> 5 binary     Ybin       ZHigh   0.1299  0.4758  1.914  0.2486  0.02622 0.811812
#> 6 binary     Ybin           X   0.3260  5.3355  4.087  1.3056  0.13762 0.212212
#>      p.adj
#> 1 0.007007
#> 2 0.599600
#> 3 0.299299
#> 4 0.599600
#> 5 0.399399
#> 6 0.899900

# Adjust a single fitted model and inspect its adjusted p-values
adjusted_model <- p.adjust(mod)
summary(adjusted_model)
#> 
#> Call:
#> flipscores(formula = Y ~ Z + X, family = "poisson(link='log')", 
#>     data = dt, flips = flips, x = TRUE)
#> 
#> Coefficients:
#>             estimate   score      se       z    pcor     p
#> (Intercept)   0.1521  5.2495  5.6673  0.9263  0.1037 0.355
#> ZLow          0.1972  4.2736  4.6635  0.9164  0.1056 0.327
#> ZHigh         0.3658  8.7079  4.9127  1.7725  0.2018 0.058
#> X             0.4440 50.4787 10.6421  4.7433  0.4699 0.001
#> 
#> (Dispersion parameter for poisson family taken to be 1)
#> 
#>     Null deviance: 108.297  on 89  degrees of freedom
#> Residual deviance:  82.096  on 86  degrees of freedom
#> AIC: 271.84
#> 
#> Number of Fisher Scoring iterations: 5

# Numeric input uses the standard stats methods
p.adjust(c(first = 0.01, second = 0.04, third = 0.20), method = "BH")
#>  first second  third 
#>   0.03   0.06   0.20
```

Use the exported
[`p.adjust()`](https://livioivil.github.io/flipscores/reference/jfs-methods.md)
generic for result objects;
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) itself does
not dispatch on their classes.

[`combine_tests()`](https://livioivil.github.io/flipscores/reference/combine_tests.md)
tests a combined hypothesis over all tests, over groups defined by
summary columns, or over an explicit list of test columns.
[`combine_contrasts()`](https://livioivil.github.io/flipscores/reference/combine_tests.md)
combines the coefficients belonging to each model term, such as the two
coefficients of `Z`.

``` r

# Overall test, using maxT by default
summary(combine_tests(joint))
#>     model coefficient stat ntests     S        p
#> 1 overall        many maxT      6 4.743 0.001001

# Combine the evidence for each coefficient across the two models
summary(combine_tests(joint, by = "coefficient", comb_funct = "Fisher"))
#>   model coefficient   stat ntests     S        p
#> 1  ZLow        ZLow Fisher      2 8.457 0.001001
#> 2 ZHigh       ZHigh Fisher      2 3.203 0.168168
#> 3     X           X Fisher      2 3.055 0.189189

# Select tests by their Tspace column names
selected <- list(X_across_models = c("counts.X", "binary.X"))
summary(combine_tests(joint, by_list = selected))
#>             model coefficient stat ntests     S        p
#> 1 X_across_models        ZLow maxT      2 4.743 0.001001

# Global tests for each term within each model
summary(combine_contrasts(joint))
#>      model coefficient        stat ntests        S        p
#> 1 counts.1           Z Mahalanobis      2 8.915040 0.006006
#> 2 counts.2           X Mahalanobis      1 0.060652 0.058058
#> 3 binary.1           Z Mahalanobis      2 4.127062 0.115115
#> 4 binary.2           X Mahalanobis      1 0.007598 0.811812
```

### Factor comparisons and custom contrasts

[`flipscores_contrasts()`](https://livioivil.github.io/flipscores/reference/flipscores_contrasts.md)
accepts factor contrast formulas with a syntax similar to `emmeans`, or
a custom matrix whose rows are linear functions of the model
coefficients. Contrast estimates are on the model’s linear predictor
scale. Convert the result with
[`as.jfs()`](https://livioivil.github.io/flipscores/reference/as.jfs.md)
to adjust its p-values.

``` r

binary_glm <- models$binary

pairwise_tests <- flipscores_contrasts(binary_glm, pairwise ~ Z,
                                      flips = flips)
pairwise_tests
#> Flip-score custom contrasts
#> Call: flipscores_contrasts(model = binary_glm, specs = pairwise ~ Z)
#> score_type = standardized, n_flips = 999, alternative = two.sided
#> 
#>        contrast estimate   Score p.value
#>   Control - Low   0.8748  3.0435 0.12412
#>  Control - High  -0.1299 -0.4758 0.81181
#>      Low - High  -1.0047 -3.5188 0.07908
summary(p.adjust(as.jfs(pairwise_tests), method = "maxT"))
#>         contrast estimate   Score p.value  p.adj
#> 1  Control - Low   0.8748  3.0435 0.12412 0.2993
#> 2 Control - High  -0.1299 -0.4758 0.81181 0.8999
#> 3     Low - High  -1.0047 -3.5188 0.07908 0.1992

# Dunnett-like comparisons against Control, the first factor level
flipscores_contrasts(binary_glm, dunnett ~ Z, flips = flips)
#> Flip-score custom contrasts
#> Call: flipscores_contrasts(model = binary_glm, specs = dunnett ~ Z)
#> score_type = standardized, n_flips = 999, alternative = two.sided
#> 
#>        contrast estimate   Score p.value
#>   Low - Control  -0.8748 -3.0435  0.1241
#>  High - Control   0.1299  0.4758  0.8118

# Choose a different reference level
flipscores_contrasts(binary_glm, trt.vs.ctrl ~ Z, ref = "Low",
                     flips = flips)
#> Flip-score custom contrasts
#> Call: flipscores_contrasts(model = binary_glm, specs = trt.vs.ctrl ~ 
#>     Z, ref = "Low")
#> score_type = standardized, n_flips = 999, alternative = two.sided
#> 
#>       contrast estimate Score p.value
#>  Control - Low   0.8748 3.044 0.12412
#>     High - Low   1.0047 3.519 0.07908

# A coefficient contrast matrix: High minus Control, adjusted for X
K <- matrix(0, nrow = 1, ncol = length(coef(binary_glm)),
            dimnames = list("High - Control", names(coef(binary_glm))))
K[1, "ZHigh"] <- 1
flipscores_contrasts(binary_glm, linfct = K, flips = flips)
#> Flip-score custom contrasts
#> Call: flipscores_contrasts(model = binary_glm, linfct = K)
#> score_type = standardized, n_flips = 999, alternative = two.sided
#> 
#>        contrast estimate  Score p.value
#>  High - Control   0.1299 0.4758  0.8118
```

For interactions, include the conditioning factor after `|` to obtain
comparisons within its levels.

``` r

dt$sex <- factor(rep(c("F", "M"), length.out = n))
interaction_glm <- glm(Ybin ~ Z * sex + X, data = dt, family = binomial())
flipscores_contrasts(interaction_glm, pairwise ~ Z | sex, flips = flips)
#> Flip-score custom contrasts
#> Call: flipscores_contrasts(model = interaction_glm, specs = pairwise ~ 
#>     Z | sex)
#> score_type = standardized, n_flips = 999, alternative = two.sided
#> 
#>            contrast  estimate     Score p.value
#>   Control - Low | F -0.002095 -0.003422 0.99800
#>  Control - High | F -0.310520 -0.523788 0.72973
#>      Low - High | F -0.308426 -0.519452 0.73173
#>   Control - Low | M  1.809095  3.064933 0.01702
#>  Control - High | M  0.056456  0.090463 0.94795
#>      Low - High | M -1.752639 -2.996643 0.03003
```

## Bug reports

If you encounter a bug, please file a
[reprex](https://github.com/tidyverse/reprex) (minimal reproducible
example) on [github](https://github.com/livioivil/flipscores/issues).

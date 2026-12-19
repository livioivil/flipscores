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
                    to_be_tested = "X", alternative = "greater",
                    flips = flips)
mod_x$summary_table
#>   .assign response coefficient  estimate   score       se        z      pcor
#> X       2        Y           X 0.4440212 50.4787 10.64208 4.743311 0.4699345
#>             p
#> X 0.001001001
```

Use the coefficient names from `names(coef(mod))` in `to_be_tested`. For
example, the factor `Z` has coefficients `ZLow` and `ZHigh`.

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
#> Model 2 vs Model 1      1    0.096346 0.001001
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
                     to_be_tested = "X", flips = flips)
binary$summary_table
#>   .assign response coefficient  estimate    score       se        z      pcor
#> X       2     Ybin           X 0.3259728 5.335452 4.086607 1.305595 0.1376218
#>           p
#> X 0.2122122

negative_binomial <- flipscores(Ynb ~ Z + X, data = dt,
                                family = "negbinom",
                                to_be_tested = "X", flips = flips)
negative_binomial$summary_table
#>   .assign response coefficient  estimate    score       se        z      pcor
#> X       2      Ynb           X 0.5894862 32.65189 7.685991 4.248235 0.4554586
#>             p
#> X 0.001001001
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
linear$summary_table
#>   .assign response coefficient    score    p.values
#> 1      NA       Y1           X 55.02558 0.001001001

linear_multi <- flipscores_lm(cbind(Y1, Y2) ~ Z + X, data = dt,
                              tested_coeffs = "X", flips = flips)
linear_multi$summary_table
#>   .assign response coefficient    score    p.values
#> 1      NA       Y1           X 55.02558 0.001001001
#> 2      NA       Y2           X 38.54845 0.001001001
```

### Joint tests across models or responses

Pass a named list of fitted GLMs to
[`flipscores()`](https://livioivil.github.io/flipscores/reference/flipscores.md)
to test several models with synchronized flips. The models may use
different response families. The result has class `jfs`;
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) extracts
its summary table.

``` r

models <- list(
  counts = glm(Y ~ Z + X, data = dt, family = poisson()),
  binary = glm(Ybin ~ Z + X, data = dt, family = binomial())
)
joint <- flipscores(models, to_be_tested = c("X", "ZLow", "ZHigh"),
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
  data = dt, family = gaussian(), to_be_tested = "X", flips = flips
)
as.data.frame(joint_formulas)
#>    model .assign response coefficient  estimate    score        se        z
#> 1  first       2       Y1           X 0.7877086 55.02558 10.724997 5.130592
#> 2 second       2       Y2           X 0.5518333 38.54845  9.555715 4.034073
#>        pcor           p
#> 1 0.5500572 0.001001001
#> 2 0.4324980 0.001001001

joint_response <- flipscores(cbind(Y1, Y2) ~ Z + X, data = dt,
                              family = gaussian(), to_be_tested = "X",
                              flips = flips)
as.data.frame(joint_response)
#>   model .assign response coefficient  estimate    score        se        z
#> 1  mod1       2       Y1           X 0.7877086 55.02558 10.724997 5.130592
#> 2  mod2       2       Y2           X 0.5518333 38.54845  9.555715 4.034073
#>        pcor           p
#> 1 0.5500572 0.001001001
#> 2 0.4324980 0.001001001
```

### Multiple testing and combined hypotheses

[`flipscores::p.adjust()`](https://livioivil.github.io/flipscores/reference/jfs-methods.md)
adds adjusted p-values to the result’s summary table. The `maxT` and
`minP` methods use the synchronized flip distribution.

``` r

adjusted <- flipscores::p.adjust(joint, method = "maxT")
as.data.frame(adjusted)
#>    model .assign response coefficient   estimate     score        se          z
#> 1 counts       1        Y        ZLow  0.1972401  4.273627  4.663523  0.9163946
#> 2 counts       1        Y       ZHigh  0.3657580  8.707871  4.912686  1.7725276
#> 3 counts       2        Y           X  0.4440212 50.478703 10.642081  4.7433113
#> 4 binary       1     Ybin        ZLow -0.8748267 -3.043548  1.881955 -1.6172267
#> 5 binary       1     Ybin       ZHigh  0.1298901  0.475813  1.914264  0.2485618
#> 6 binary       2     Ybin           X  0.3259728  5.335452  4.086607  1.3055948
#>          pcor           p       p.adj
#> 1  0.10562216 0.327327327 0.002002002
#> 2  0.20181941 0.058058058 0.599599600
#> 3  0.46993450 0.001001001 0.299299299
#> 4 -0.17064960 0.124124124 0.499499499
#> 5  0.02621803 0.811811812 0.399399399
#> 6  0.13762179 0.212212212 0.899899900

adjusted_minp <- flipscores::p.adjust(joint, method = "minP")
as.data.frame(adjusted_minp)
#>    model .assign response coefficient   estimate     score        se          z
#> 1 counts       1        Y        ZLow  0.1972401  4.273627  4.663523  0.9163946
#> 2 counts       1        Y       ZHigh  0.3657580  8.707871  4.912686  1.7725276
#> 3 counts       2        Y           X  0.4440212 50.478703 10.642081  4.7433113
#> 4 binary       1     Ybin        ZLow -0.8748267 -3.043548  1.881955 -1.6172267
#> 5 binary       1     Ybin       ZHigh  0.1298901  0.475813  1.914264  0.2485618
#> 6 binary       2     Ybin           X  0.3259728  5.335452  4.086607  1.3055948
#>          pcor           p       p.adj
#> 1  0.10562216 0.327327327 0.007007007
#> 2  0.20181941 0.058058058 0.599599600
#> 3  0.46993450 0.001001001 0.299299299
#> 4 -0.17064960 0.124124124 0.599599600
#> 5  0.02621803 0.811811812 0.399399399
#> 6  0.13762179 0.212212212 0.899899900
```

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
#> 1 X_across_models        <NA> maxT      2 4.743 0.001001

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
as.data.frame(flipscores::p.adjust(as.jfs(pairwise_tests), method = "maxT"))
#>         contrast   estimate     Score    p.value     p.adj
#> 1  Control - Low  0.8748267  3.043548 0.12412412 0.2992993
#> 2 Control - High -0.1298901 -0.475813 0.81181181 0.8998999
#> 3     Low - High -1.0047168 -3.518813 0.07907908 0.1991992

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

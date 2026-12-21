# Regression Analysis

<p align="center">
  <img src=".github/kapak.gif" alt="Eleven points and a fitted line. One point is flagged, and refitting without it moves the slope from 0.50 to 0.35" width="100%">
</p>

<p align="center"><b>Find the one data point that is bending your regression, before it bends your decision.</b></p>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-PolyForm%20Noncommercial-0b2545" alt="license: PolyForm Noncommercial"></a>
  <a href="DESCRIPTION"><img src="https://img.shields.io/badge/R-4.1%2B-276DC3" alt="R: 4.1%2B"></a>
  <a href="tests/testthat"><img src="https://img.shields.io/badge/tests-363%20passing-2e7d32" alt="tests: 363 passing"></a>
</p>

<p align="center">
  <a href="#try-it">Try it</a> · <a href="#what-it-checks">What it checks</a> · <a href="#why-trust-it">Why trust it</a> · <a href="README.tr.md">Türkçe</a>
</p>


A regression always draws a line. Whether you should believe that line is a separate question, and this package answers it: it fits the model, checks the assumptions, flags the points that pull it, and suggests a fix when something is off.

## The test above

Anscombe's third data set has 11 points. Ten sit on a straight line; one does not.

- A plain fit gives a slope of **0.50**.
- `etki_tanilari` flags point 3: Cook's distance **1.39**, above the usual limit of 1.
- Fit again without it and the slope is **0.35**.

A 30% smaller effect, from one row.

## Try it

```r
# install.packages("remotes")
remotes::install_github("FlyerFukas/regression-analysis")

library(regresyon)
d <- data.frame(x = anscombe$x3, y = anscombe$y3)
etki_tanilari(y ~ x, d)               # which points pull the line, and by how much
regresyon_coz(mpg ~ wt + hp, mtcars)  # model, tests, diagnostics and fixes in one call
```

Each result explains itself in a Turkish sentence and lists the assumptions it checked.

## What it checks

| Problem | What you get |
|---|---|
| One point pulls the line | Leverage, Cook's distance, DFFITS, DFBETAS, PRESS |
| Variables that say the same thing | VIF, condition numbers, ridge and principal component regression |
| Errors that are not well behaved | Box-Cox, weighted and robust regression, Cochrane-Orcutt |
| Too many or too few variables | Partial F tests, Cp, AIC, BIC, stepwise selection |
| A yes/no or count outcome | Logistic and Poisson regression |

## Why trust it

363 automated checks. Results are compared with R's `lm` and `anova`, and with the `car`, `lmtest`, `MASS` and `leaps` packages. Worked examples are recomputed by hand, and simulations check unbiasedness and interval coverage. Some methods follow Montgomery, Peck and Vining, *Introduction to Linear Regression Analysis* (5th ed.).

Related: [time-series-forecasting](https://github.com/FlyerFukas/time-series-forecasting) for data over time, [linear-models](https://github.com/FlyerFukas/linear-models) for comparing models with an F test.

## Licence

Source-available. Free for personal use, study and research under [PolyForm Noncommercial 1.0.0](LICENSE). Commercial use needs a licence: see [COMMERCIAL.md](COMMERCIAL.md).

# bits: Bayes Interaction Tools

`bits` is an R package that scores how strongly pairs of predictors interact. It fits a Bayesian additive regression trees (BART) model and computes SHAP interaction values from the fitted trees. Each pair gets one score per posterior draw, so you can see how uncertain the score is.

It supports grouped data, such as patients within clinics, through a random effect for the group.

**Status:** version 0.3.0. Functions may still change.

## Installation

```r
install.packages("remotes")
remotes::install_github("chenhz1223/bits")
```

`bits` contains C++ code, so installing it from GitHub needs a C++ compiler. On a Mac, run `xcode-select --install` in Terminal. On Windows, install [Rtools](https://cran.r-project.org/bin/windows/Rtools/). You don't need Python.

## Example

In this simulated data, `dose` and `marker` interact. The other predictors only have effects of their own, and each clinic has its own level.

```r
library(bits)

set.seed(1)
d <- data.frame(
  age    = rnorm(200),
  dose   = rnorm(200),
  weight = rnorm(200),
  marker = rnorm(200),
  clinic = factor(rep(1:10, 20))
)
clinic_effect <- rnorm(10)
d$y <- d$age + d$weight + d$dose * d$marker + clinic_effect[d$clinic] + rnorm(200, sd = 0.3)

fit <- fit_interaction(y ~ bart(age + dose + weight + marker) + (1 | clinic), data = d)
print(summary(fit), digits = 2)
```

```
             pair   mean lower upper first top3 first_se
1   marker : dose 0.3433  0.32 0.371     1 1.00        0
2 marker : weight 0.0162  0.00 0.049     0 0.52        0
3      dose : age 0.0152  0.00 0.051     0 0.47        0
4    marker : age 0.0150  0.00 0.062     0 0.44        0
5   weight : dose 0.0095  0.00 0.031     0 0.28        0
6    weight : age 0.0092  0.00 0.030     0 0.29        0
```

`mean`, `lower` and `upper` are the average score and its 95% posterior score interval. `first` and `top3` are the shares of posterior draws in which the pair ranks first or in the first 3. `first_se` estimates how exact the share `first` is with this number of draws: see `?summary.bits_fit`.

The real pair stands out. Its true score in this dataset is 0.349. Your numbers may differ slightly on another computer or with other package versions.

Without groups, leave out the group term: `y ~ age + dose + weight + marker`.

To see whether the chains agree, install the optional package `posterior` once:

``` r
install.packages("posterior")
diagnose_interactions(fit)
```

Start with the default 4 chains. If they disagree, use longer chains. `?summary.bits_fit` explains when to use more chains instead.

`plot(fit)` shows the same scores:

<img src="man/figures/README-strength.png" width="600" alt="Average score and 95% posterior score interval of each pair. The pair marker and dose is far above the others.">

`plot(fit, type = "shape")` shows how the interaction value of the highest pair changes with its two predictors. Here, the interaction raises the outcome when `dose` and `marker` are both high or both low, and lowers it when one is high and the other low:

<img src="man/figures/README-shape.png" width="600" alt="Interaction value against dose, colored by marker. It rises with dose for high marker values and falls for low ones.">

`plot(fit, type = "heatmap")` shows all pairs at once, and `tree_summary(fit)` shows what the trees look like. If you only need the scores, `calc.interaction()` returns them as a data frame with one row per posterior draw.

## How the score works

1. BART predicts the outcome as a sum of many small trees, and gives many posterior draws of that sum.
2. For each draw, `bits` adds the signed SHAP interaction values of a pair over the trees. Effects that cancel between trees therefore do not count.
3. The score is the absolute value of that sum, averaged over the observations.

For a numeric outcome, scores are in the units of the outcome. SHAP splits an interaction equally between the two variables, so a score covers one half of it.

See `?calc.interaction` for the details.

## Limits

- **A pair can come first without an interaction.** A draw with a positive score has at least one leader, even if nothing interacts. Positive ties share first place. An all-zero draw has no leader. With the interaction removed from the example above, the highest pair scored 0.020. Look at how far a pair stands out, not only at its rank. `bits` does not give a cutoff or a significance test.
- **It can miss weak interactions in small data.** We simulated 100 datasets per setting, with 10 predictors and the default trees. With 200 rows, the real pair came first in 17 of 100 datasets when the interaction was weak, 90 when it was medium and 100 when it was strong. With 500 rows it was 83, 100 and 100.
- **Correlated predictors and curved effects cause wrong rankings.** For the same medium interaction and 200 rows, the real pair came first in 22 of 100 datasets with predictors correlated at 0.6, and in 76 with strongly curved effects.
- **Variables that do not interact can come first.** With no interaction at all, the two predictors with the strongest effects of their own came first in 21 to 52 of 100 datasets, depending on the setting.
- **Categorical predictors with many categories rank too high.** With no interaction at all, 200 rows and 4, 10 or 20 predictors, a pair with a 6-category predictor came first in 86 to 96 of 100 datasets, although only 19% to 50% of the pairs had one. We tried two corrections with shuffled data and one with a different prior. None of them passed all the rules we had set beforehand.
- **The ranking can change if you fit the model again.** With 10 predictors and the default 4 chains, the shares of first places changed by at most 0.10 in 76% and 65% of the datasets in two simulations. With 40 chains it was 98% and 99%, and with 4 chains that were 10 times as long 94% in the first one. This makes the ranking more repeatable, not more correct.
- **Scores are often too small, and the intervals are not reliable.** With 200 rows, a medium interaction scored 38% of its true size on average. The 95% intervals contained the true score in 23 to 93 of 100 datasets, depending on the setting.
- **A linear model can do better.** A linear mixed model with all product terms ranked the real pair first as often or more often in most settings, but it was given the exact shape of the interaction. `bits` did better when effects were curved or the interaction was a step.
- **Scores can change a little between runs.** With groups, repeating the same call can occasionally give slightly different scores, even with the fixed seed.
- **Only predictors inside `bart()` are scored.** A predictor outside it enters as a straight line.
- **Categorical predictors are scored as one variable.** Use `categories = "separate"` for one score per category.
- **Yes/no outcomes must be coded 0 and 1.** Their scores are on the probit scale.
- **Transformations** such as `log(dose)` must be added to the data as columns before they can be scored.
- **It has mostly been run on macOS.** The tests also passed on Linux and Windows, but nearly all simulations above were run on a Mac.

The `Python` folder holds earlier experiments with other models. They are not part of the R package, and some no longer run with current Python packages.

## Related work

[`bartMan`](https://CRAN.R-project.org/package=bartMan) visualizes variable importance and interactions, with their uncertainty, for models from `BART`, `dbarts` and `bartMachine`.

`bits` builds on [`stan4bart`](https://CRAN.R-project.org/package=stan4bart) and [`dbarts`](https://CRAN.R-project.org/package=dbarts) for the models. It computes the interaction values with its own C++ code, which is tested against saved results from the Python package [`shap`](https://github.com/shap/shap).

## Use of AI

I used Claude, an AI assistant made by Anthropic, to find and fix bugs and to draft code, tests and documentation, including this README. I made the decisions about the method, and I reviewed and committed the changes.

## License

MIT. See [LICENSE.md](LICENSE.md).

# bits: Bayes Interaction Tools

`bits` is an R package that scores how strongly pairs of predictors interact. It fits a Bayesian additive regression trees (BART) model and computes SHAP interaction values from the fitted trees. Each pair gets one score per posterior draw, so you can see how uncertain the score is.

It supports grouped data, such as patients within clinics, through a random effect for the group.

**Status:** in development. There is no release yet, and functions may change.

## Installation

```r
install.packages("remotes")
remotes::install_github("chenhz1223/bits")
```

The SHAP step runs in Python. You don't need to set it up: the first time you score a model, `reticulate` downloads Python and the packages `bits` needs. That requires an internet connection.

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

scores <- calc.interaction(y ~ bart(age + dose + weight + marker) + (1 | clinic), data = d)

# mean score and 95% interval for each pair
summary_table <- t(apply(scores, 2, function(s) c(mean = mean(s), quantile(s, c(0.025, 0.975)))))
round(summary_table[order(-summary_table[, "mean"]), ], 3)
```

```
                 mean  2.5% 97.5%
marker : dose   0.343 0.307 0.380
marker : age    0.007 0.000 0.044
marker : weight 0.005 0.000 0.031
weight : age    0.005 0.000 0.031
dose : age      0.004 0.000 0.033
weight : dose   0.003 0.000 0.020
```

The real pair stands out. Its true score in this dataset is 0.349.

Without groups, leave out the group term: `y ~ age + dose + weight + marker`.

## How the score works

1. BART predicts the outcome as a sum of many small trees, and gives many posterior draws of that sum.
2. For each draw, `bits` adds the signed SHAP interaction values of a pair over the trees. Effects that cancel between trees therefore do not count.
3. The score is the absolute value of that sum, averaged over the observations.

For a numeric outcome, scores are in the units of the outcome. SHAP splits an interaction equally between the two variables, so a score covers one half of it.

See `?calc.interaction` for the details.

## Limits

- **Scores are never negative, so some pair always comes first.** With the interaction removed from the example above, the highest pair scored 0.022. Look at how far a pair stands out, not only at its rank. `bits` does not give a cutoff or a significance test.
- **Accuracy has not been studied yet.** The tests use small simulated datasets with 4 predictors. A larger simulation study is planned.
- **Only predictors inside `bart()` are scored.** A predictor outside it enters as a straight line.
- **Categorical predictors are scored one category at a time,** not as a whole.
- **Yes/no outcomes must be coded 0 and 1.** Their scores are on the probit scale.
- **Transformations** such as `log(dose)` must be added to the data as columns before they can be scored.
- **It has only been run on macOS so far.**

The `Python` folder holds earlier experiments with other models. They are not part of the R package, and some no longer run with current Python packages.

## Related work

[`bartMan`](https://CRAN.R-project.org/package=bartMan) visualizes variable importance and interactions, with their uncertainty, for models from `BART`, `dbarts` and `bartMachine`.

`bits` builds on [`stan4bart`](https://CRAN.R-project.org/package=stan4bart) and [`dbarts`](https://CRAN.R-project.org/package=dbarts) for the models, and on [`shap`](https://github.com/shap/shap) for the interaction values.

## Use of AI

I used Claude, an AI assistant made by Anthropic, to find and fix bugs and to draft code, tests and documentation, including this README. I made the decisions about the method, and I reviewed and committed the changes.

## License

MIT. See [LICENSE.md](LICENSE.md).

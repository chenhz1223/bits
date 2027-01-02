# bits: Bayes Interaction Tools

`bits` is an R package that scores how strongly pairs of predictors interact. It fits a Bayesian additive regression trees (BART) model and computes SHAP interaction values from the fitted trees. Each pair gets one score per posterior draw, so you can see how uncertain the score is.

It supports grouped data, such as patients within clinics, through a random effect for the group.

**Status:** version 0.10.0. Functions may still change.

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

If you study a treatment given within clinics, and its effect may differ between clinics, use `(1 + treatment | clinic)` instead of `(1 | clinic)`. Otherwise, ordinary differences between clinics can look like an interaction. `?calc.interaction` explains this, and the warning that `stan4bart` then shows.

`plot(fit)` shows the same scores:

<img src="man/figures/README-strength.png" width="600" alt="Average score and 95% posterior score interval of each pair. The pair marker and dose is far above the others.">

`plot(fit, type = "shape")` shows how the interaction value of the highest pair changes with its two predictors. Here, the interaction raises the outcome when `dose` and `marker` are both high or both low, and lowers it when one is high and the other low:

<img src="man/figures/README-shape.png" width="600" alt="Interaction value against dose, colored by marker. It rises with dose for high marker values and falls for low ones.">

`plot(fit, type = "heatmap")` shows all pairs at once, and `tree_summary(fit)` shows what the trees look like. If you only need the scores, `calc.interaction()` returns them as a data frame with one row per posterior draw.

## Does the ranking hold up?

A ranking can change if you fit the model again. This example fits the same model twice with different seeds. Here, `x3` and `x4` interact. `diagnose_interactions()` needs the optional package `posterior`.

```r
# install.packages("posterior")
library(bits)

set.seed(1)
d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200))
d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(200, sd = 0.3)

fit1 <- fit_interaction(y ~ x1 + x2 + x3 + x4, d, seed = 1, keep_trees = FALSE)
fit2 <- fit_interaction(y ~ x1 + x2 + x3 + x4, d, seed = 501, keep_trees = FALSE)

diagnose_interactions(fit1)
compare_pairs(fit1, c("x3", "x4"), c("x1", "x2"))
compare_rankings(fit1, fit2)
```

1. **Do the chains agree?** `diagnose_interactions()` compares the chains within one fit, and `plot(fit1, type = "chains")` draws them. For `x4 : x3`, the average score is between 0.37 and 0.38 in every chain, and the pair ranks first in every draw. But `rhat` is 1.14 and `ess_bulk` is only 19, which means that the chains move slowly. So the leader is clear, while the last digits of its score are not. With chains 5 times as long, `rhat` was still 1.06. If your chains disagree about the ranking, use longer chains. `?summary.bits_fit` explains when to use more chains instead.
2. **Is one pair clearly ahead of another?** `compare_pairs()` takes the difference within each draw. Choose the two pairs before you look at the scores. Here `x4 : x3` scores higher than `x2 : x1` in every draw, by 0.36 on average.
3. **Does another seed give the same ranking?** `compare_rankings()` shows the leader and the first-place shares of both fits:

```
Highest average score      x4 : x3 in both fits
Largest change in `first`  0.000
In the top 3 of both       2 pairs (3 in fit 1, 3 in fit 2)

    pair rank1 rank2 mean1 mean2 first1 first2 change
 x4 : x3     1     1 0.378 0.379  1.000  1.000  0.000
 x2 : x1     2     2 0.019 0.018  0.000  0.000  0.000
 x4 : x1     4     4 0.010 0.009  0.000  0.000  0.000
 x4 : x2     3     5 0.011 0.008  0.000  0.000  0.000
 x3 : x1     6     3 0.009 0.011  0.000  0.000  0.000
(1 more pair)

The predictor values could not be compared, because a fit with `keep_trees = FALSE` does not keep them.
A repeatable ranking can still favor a pair that does not interact.
```

The leader is the same. The order of the weak pairs below it changes, so do not read much into it. This is an easy example with a strong interaction. A ranking that repeats does not show that a pair really interacts.

`keep_trees = FALSE` makes the fits much smaller in memory and when you save them. Fitting still needs the trees, so it does not take less memory. `plot(fit, type = "shape")` and `tree_summary()` need a fit with trees.

The guide [How much does a result depend on the settings?](vignettes/sensitivity.Rmd) goes through these checks for a treatment effect that changes with age, and compares the result with the truth.

## How does a treatment effect change?

For a treatment coded 0/1, three functions help you look at one characteristic, such as age. Here, `fit` is a model with `treatment` and `age` inside `bart()`, and `d` is its data:

```r
treatment_support(fit, "treatment", "age", d)
by_age <- contrast_by_region(fit, "treatment", "age", d)
by_age
plot(by_age)
```

`treatment_support()` counts the rows per arm in each region of age. `contrast_by_region()` adds the average difference between treatment and no treatment there, as the trees predict it, minus its average over all rows. `contrast_treatment()` gives this difference for each row and posterior draw. Both need a fit with trees. For a yes/no outcome, the difference is on the probit scale.

These are estimates without intervals, and strong changes often look too small. They are effects of the treatment only if the design of the study supports that. The guide above has a full example.

`discover_modifier()` goes one step further, for a numeric or 0/1 outcome. Some clinics choose the characteristic, and a linear mixed model with a smooth curve estimates the change in the others:

```r
result <- discover_modifier(y ~ bart(treatment + age + bmi) + (1 + treatment | clinic), d, "treatment",
                            candidates = c("age", "bmi"), group = "clinic", split = "clinic", interval = "regional")
result
plot(result)
```

We compared this curve with that of the trees in a simulation, with a known characteristic and all 20 clinics. For U-shaped changes, its error was 33% to 64% smaller. For sudden jumps, it was 7% to 98% larger, and when nothing changed the effect, 77% to 167% larger. After a split by clinic, the curve is less precise, because it uses only some of the clinics. `interval = "regional"` adds 95% confidence intervals for the average change in each region. On average over the regions, 91% to 98% of them contained the truth, depending on the setting. These numbers are for a numeric outcome and one row per patient.

The result also says if the choice is clear, which means that the characteristic ranks first in more than 80% of the draws. In simulations in which at least one true modifier was a candidate, 99.0% to 99.9% of the clear choices identified a true modifier, depending on the type of outcome. The rule also gave a clear choice in 22 of 11,200 datasets without a modifier, and in 6 of 200 in which the true modifier was not among the candidates. A clear choice describes the ranking among your candidates. It does not establish that the treatment effect varies, and the percentages are not the probability that your result is right.

Clear choices can be rare. With a true modifier among the candidates, 53% of the choices were clear for numeric outcomes, 49% for yes/no outcomes and 25% for several visits. For a strong U-shape with 200 patients who choose and eight correlated candidates, it was only 4 of 100.

For several visits per patient, add `(1 | patient)` to the formula and name the column in `patient`. For a 0/1 outcome, with one row per patient, the curve shows the change of the risk difference. It has no intervals, because they did not pass our simulation. A characteristic with a strong effect of its own on a 0/1 outcome is chosen more often, even if it does not change the treatment effect on the scale of `bits`. `?discover_modifier` has the numbers for both.

`refit_modifier()` estimates the same curve for a fit that you already have, always without intervals. The guide [How does a treatment effect change with one characteristic?](vignettes/modifier.Rmd) shows an example in which the curve is useful and one in which it is misleading.

## Which pairs compete for first place?

If the question concerns dose, you can use the fit from the first example to rank only pairs involving dose:

```r
dose_fit <- restrict_pairs(fit, "dose")
summary(dose_fit)
```

This reuses the original scores, even with `keep_trees = FALSE`. To score fewer pairs from the start,
pass `pairs_with = "dose"` to `fit_interaction()`. Decide which pairs matter before looking at the scores.
A pair can win more often simply because fewer pairs compete, even when nothing interacts.

## How the score works

1. BART predicts the outcome as a sum of many small trees, and gives many posterior draws of that sum.
2. For each draw, `bits` adds the signed SHAP interaction values of a pair over the trees. Effects that cancel between trees therefore do not count.
3. The score is the absolute value of that sum, averaged over the observations.

For a numeric outcome, scores are in the units of the outcome. SHAP splits an interaction equally between the two variables, so a score covers one half of it.

See `?calc.interaction` for the details.

## Limits

- **A pair can come first without an interaction.** A draw with a positive score has at least one leader, even if nothing interacts. Positive ties share first place. An all-zero draw has no leader. With the interaction removed from the example above, the highest pair scored 0.020. Look at how far a pair stands out, not only at its rank. `bits` does not give a cutoff or a significance test.
- **It finds interactions better than it measures them.** We simulated 6,400 datasets with a randomized treatment and one patient characteristic that changes its effect. With 1,000 patients, the real pair had the highest average score in 85.5% to 100% of the datasets. With 400 patients, it was 90.5% to 100% for a strong interaction and 39% to 84.5% for a weak one. But the typical estimated curve was too flat in every setting, most of all for U-shaped effects. In 5 of these settings, chains 10 times as long hardly changed that: see `?plot.bits_fit`.
- **The first place can hide a second modifier.** In 200 simulated datasets with two equally strong patient characteristics that changed the treatment effect, both were among the top three pairs in 92% to 93%. But the U-shaped one came first in only 7% to 9%, and the threshold in 91% to 92%. So look at the top three pairs.
- **A simple test can find more, above all for yes/no outcomes.** We compared `bits` with a test of each candidate in a linear model. For numeric outcomes and several visits, `bits` mostly chose the right characteristic more often. For yes/no outcomes, both were right in 90% of the datasets, but the test was better in all 8 settings with a U-shape, such as 94% compared with 79%. With a true modifier among the candidates, clear choices of `bits` were right in 99.0% to 99.9%, and those of the test in 67% to 95%, but the test made more of them.
- **A split finds less, and using the same data twice finds too much.** With 400 patients and a strong U-shape, `bits` chose the right one of eight characteristics in 93% to 95% of the datasets with all data, but in only 63% to 72% with half of the clinics. Without any modifier, a test of the curve gave p < 0.05 in 17% to 23% of the datasets if the same data chose the characteristic. With other clinics for the curve, it was 5% to 7%.
- **The smooth curve hides jumps.** `discover_modifier()` and `refit_modifier()` turn a threshold into a slope. Do not read a cutoff for treatment from it.
- **Finding out why clinics differ takes many clinics.** With `(1 + treatment | clinic)`, a clinic characteristic that really changed the treatment effect was in the highest pair in at least 80% of the simulated datasets only with 40 clinics, or with 20 clinics of about 50 patients. With `(1 | clinic)` and about 50 patients per clinic, some pair ranked first in more than half of the draws in 13.5% to 81.5% of the datasets, although no clinic characteristic mattered.
- **Several rows per patient need a patient term.** In 400 simulated datasets with a numeric outcome, 4 visits per patient, a treatment randomized between patients and no interaction, some pair ranked first in more than half of the draws in 26% without `(1 | patient)`, and in 5% with it. With the term, a patient characteristic that changed the treatment effect was in the highest pair in 93% to 98% of the datasets with 250 patients, but only in 42% to 75% with 100 patients.
- **Yes/no outcomes need enough events.** With 20 clinics, a randomized treatment and a strong interaction, the real pair had the highest average score in 88% to 100% of the simulated datasets with about 50 events or more, but only in 66% to 67% with about 20 events.
- **It can miss weak interactions in small data.** We simulated 100 datasets per setting, with 10 predictors and the default trees. With 200 rows, the real pair came first in 17 of 100 datasets when the interaction was weak, 90 when it was medium and 100 when it was strong. With 500 rows it was 83, 100 and 100.
- **Correlated predictors and curved effects cause wrong rankings.** For the same medium interaction and 200 rows, the real pair came first in 22 of 100 datasets with predictors correlated at 0.6, and in 76 with strongly curved effects.
- **Variables that do not interact can come first.** With no interaction at all, the two predictors with the strongest effects of their own came first in 21 to 52 of 100 datasets, depending on the setting.
- **Categorical predictors with many categories rank too high.** With no interaction at all, 200 rows and 4, 10 or 20 predictors, a pair with a 6-category predictor came first in 86 to 96 of 100 datasets, although only 19% to 50% of the pairs had one. We tried two corrections with shuffled data and one with a different prior. None of them passed all the rules we had set beforehand.
- **The ranking can change if you fit the model again.** With 10 predictors and the default 4 chains, the shares of first places changed by at most 0.10 in 76% and 65% of the datasets in two simulations. With 40 chains it was 98% and 99%, and with 4 chains that were 10 times as long 94% in the first one. This makes the ranking more repeatable, not more correct.
- **Scores are often too small, and the intervals are not reliable.** With 200 rows, a medium interaction scored 38% of its true size on average. The 95% intervals contained the true score in 23 to 93 of 100 datasets, depending on the setting.
- **A linear mixed model can do better if its form is right.** In our first study, a model with all products of two predictors ranked the real pair first as often or more often in most settings, but the interactions were mostly products too. `bits` did better when the interaction was a step (100 against 81 of 100 datasets), or when two other predictors had curved effects that the linear model left out (76 against 26).
- **For curved interactions, it depends on the linear model.** In the 1,600 datasets with a U-shaped interaction, it was the highest pair in 79.9% with `bits`, in 2.6% with a linear model with products, and in 88.9% when the interaction could also be curved, through squared terms. For thresholds and effects that level off, `bits` was better than both models on average, and never worse in any setting.
- **The highest pair is not always clearly ahead.** For these three nonlinear shapes, the real pair had the highest average score in 89.7% of 4,800 datasets, but ranked first in more than half of the draws in only 77.1%.
- **Scores can change a little between runs.** With groups, repeating the same call can occasionally give slightly different scores, even with the fixed seed.
- **Only predictors inside `bart()` are scored.** A predictor outside it enters as a straight line.
- **Categorical predictors are scored as one variable.** Use `categories = "separate"` for one score per category.
- **Yes/no outcomes must be coded 0 and 1.** Their scores are on the probit scale.
- **Transformations** such as `log(dose)` must be added to the data as columns before they can be scored.
- **It has mostly been run on macOS.** The tests also passed on Linux and Windows, but nearly all simulations above were run on a Mac.

The [validation report](https://github.com/chenhz1223/bits-simulations/blob/main/validation_report.md) has the simulations behind version 0.6, with failed rules, runtimes and what we did not test. The [report on the second model](https://github.com/chenhz1223/bits-simulations/blob/main/second_model/report.md) does the same for version 0.7, and the [report on visits and yes/no outcomes](https://github.com/chenhz1223/bits-simulations/blob/main/visits_and_yes_no/report.md) for version 0.8. The [report on clear choices](https://github.com/chenhz1223/bits-simulations/blob/main/clear_choice/report.md) has the simulation for version 0.9, and the [report on repeated fits](https://github.com/chenhz1223/bits-simulations/blob/main/repeat_fits/report.md) the one for version 0.10. The scripts and result tables of all our simulations are in [bits-simulations](https://github.com/chenhz1223/bits-simulations).

## Related work

[`bartMan`](https://CRAN.R-project.org/package=bartMan) visualizes variable importance and interactions, with their uncertainty, for models from `BART`, `dbarts` and `bartMachine`.

`bits` builds on [`stan4bart`](https://CRAN.R-project.org/package=stan4bart) and [`dbarts`](https://CRAN.R-project.org/package=dbarts) for the models. It computes the interaction values with its own C++ code, which is tested against saved results from the Python package [`shap`](https://github.com/shap/shap).

## Use of AI

I used Claude, an AI assistant made by Anthropic, to find and fix bugs and to draft code, tests and documentation, including this README. I made the decisions about the method, and I reviewed and committed the changes.

## License

MIT. See [LICENSE.md](LICENSE.md).

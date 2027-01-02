# bits 0.10.0

This version says how often another seed changes whether a choice is called clear. The scores, the choices and the curves have not changed.

* `print()` now says that another seed can change the label of a choice, clear or unclear, and how often this happened in our new simulation. The line appears if the chosen characteristic ranks first in more than 50% of the draws. If a true modifier was among the candidates, the label changed in almost half of the new fits with a share near 80%. Above 95%, it changed in 0.2% for numeric and yes/no outcomes, but in 12.5% with several visits. If no true modifier was among them, clear labels changed more often. The limit of 80% is the same.
* `?discover_modifier` has the results of this simulation, with 8,395 new fits of old datasets. A clear choice nearly always kept its characteristic, also when it was wrong. So another seed is no test of a choice.

# bits 0.9.1

This version corrects intervals that had no comparable patients behind them, and shows what a clear choice rests on. The scores, the choice and the curves have not changed.

* `discover_modifier()` no longer gives an interval for a region in which the values of the two arms do not overlap. Such an interval rested only on the shape of the curve, because no patient with the treatment could be compared with a similar one without it. It was possible because we only checked that both arms had a patient in the region. `discover_modifier()` and `refit_modifier()` now count the patients in the range that both arms share in each region. `print()` and `plot()` mark regions without such a range, and say if the two arms share no range at all.
* `discover_modifier()` shows what a choice rests on: the chains and draws of the first model, the share of first places in each chain, R-hat, and the number of divergent transitions. The result keeps them, with the settings, in `diagnostics$first_model`. `print()` says NOT TESTED if the first model had other settings or fewer patients than in our simulation. Before, a fit with a single draw could give a clear choice without any warning. The limit of 80% is the same.
* `plot()` now also marks an unclear choice in results that were saved before version 0.9.0.
* The README, the guide and the help now say which datasets the shares of right clear choices come from: only those with a true modifier among the candidates.
* `refit_modifier()` stops if the outcome in `data` is of another type than in the fit, such as a numeric outcome that was turned into 0 and 1. Before, it gave a curve for the new outcome next to the scores of the old one.
* The printed choice gives the number of draws and the exact percentage, such as 3,201 of 4,000 draws (80.025%). Before, it was rounded to 80.1%. If candidates tie for the first place, the line also says how often the chosen one ranks first alone, and the ranking has this share in the new column `sole`. The choice still uses `first`, as in our simulation.

# bits 0.9.0

This version says when you can trust the characteristic that `discover_modifier()` chooses. The default settings, the scores and the second model have not changed.

* `discover_modifier()` now says if its choice is clear. It is clear if the chosen characteristic ranks first in more than 80% of the draws. The result has a new element `choice`, `print()` says it in words, and `plot()` marks an unclear choice. The choice, the curve and the intervals are the same as before. In a new simulation, 99.0% to 99.9% of the clear choices were right, depending on the outcome, if a true modifier was among the candidates. When nothing changed the effect, at most 1.5% of the choices were clear. But with few patients, above all for U-shapes, a clear choice is rare. `?discover_modifier` has the numbers.

# bits 0.8.0

This version opens `refit_modifier()` and `discover_modifier()` to two more kinds of studies: several visits per patient, and yes/no outcomes. The default settings and the way scores are computed have not changed. Two checks in these functions are stricter, see below.

* `refit_modifier()` and `discover_modifier()` now work with several visits per patient. Add `(1 | patient)` to the formula and name the column in `patient`. The group, the treatment and the modifier must stay the same over all visits of a patient. Each patient counts once in all averages, however many visits there are, and a split keeps all visits of a patient together. Intervals need at least 15 patients per group on average. We tested 10, which was not clearly enough, and 20, which was.
* Both functions also work with a 0/1 outcome and one row per patient. The curve then shows the change of the risk difference, while `bits` scores interactions on the probit scale. `?refit_modifier` explains when the two can disagree. There are no intervals for yes/no outcomes, because they did not pass our simulation.
* In both functions, the column named in `patient` can no longer be a predictor in `bart()`. Before, `bart(.)` could include it without a message.
* Both functions now stop if the outcome has only two values other than 0 and 1, such as 1 and 2. Code such an outcome as 0 and 1.
* `discover_modifier()` warns if the intervals rest on fewer than 10 patients per group on average.
* The guide `vignettes/modifier.Rmd` has an example for several visits and one for a yes/no outcome. The [simulation report](https://github.com/chenhz1223/bits-simulations/blob/main/visits_and_yes_no/report.md) says what was tested and what failed.

# bits 0.7.0

This version adds a second model for curves. It estimates how a treatment effect changes with one characteristic, and can do so with other clinics than those that chose it. The default settings and the way scores are computed have not changed. A copy of the outcome in other units, or stored as text, now stops with an error if it is used as a predictor.

* The simulation studies and the validation report have moved to their own repository, [bits-simulations](https://github.com/chenhz1223/bits-simulations). The folder `simulation/`, which the news of older versions mentions, is still in the releases up to 0.6.0.
* The early Python experiments with other models, and two unfinished R scripts, have moved there too. They were not part of any release.
* New function `discover_modifier()`. It splits a study by clinic or by patient, lets one part choose the characteristic that seems to change the treatment effect, and estimates the change with the other part. If no characteristic leads, there is no curve.
* New function `refit_modifier()`. It estimates the change of the treatment effect with one characteristic of an existing fit, with a linear mixed model instead of the trees. The same data are used twice, so the result is always labelled exploratory.
* Both functions need a numeric outcome, a 0/1 treatment that varies within clinics, and one row per patient. With a split by clinic, `interval = "regional"` adds 95% confidence intervals for the average change in each region. In a simulation, 91% to 98% of them contained the truth on average over the regions, after `bits` had chosen the characteristic. Points of the curve get no intervals, because these were wrong near jumps.
* New guide `vignettes/modifier.Rmd`: how to use `discover_modifier()`, with one simulated trial in which the curve is useful and one in which it is misleading.
* The check for copies of the outcome among the predictors now also finds copies in other units, such as `2.2 * y - 5`, and numbers stored as text. These stop with an error, as exact copies already did. If a predictor matches the outcome one to one but this could also be chance or a very strong effect, such as "yes" and "no" for 1 and 0, there is a warning. A rounded copy is not found.
* Column names that contain a backtick or a backslash now work in formulas. Before, they stopped with an error.

# bits 0.6.0

This version shows how a treatment effect changes with a characteristic, such as age, and how much data that rests on. The default settings and the way scores are computed have not changed. Only a formula with `offset()` and nothing else outside `bart()` now stops.

* New function `contrast_treatment()`. For each row and posterior draw, it gives the difference between the predictions of the trees with and without a 0/1 treatment. This is a separate check next to the interaction scores. It covers everything that changes the treatment effect inside `bart()`, not one pair, and leaves out all other terms, such as slopes for clinics. For a yes/no outcome, the difference is on the probit scale.
* New function `treatment_support()`. It counts the rows, patients and groups of each treatment arm in each region of a modifier, such as age, so you can see where a curve rests on little data. By default, the regions are cut at 1 and 2 standard deviations on both sides of the mean.
* New function `contrast_by_region()`. It averages the treatment contrast over the rows in each region, and `plot()` shows it above the number of rows per arm. It gives no intervals, because in a simulation with 400 fits, 95% intervals of these averages contained the truth far too rarely for U-shapes. The help page has the numbers.
* A formula with `offset()` but without groups or other terms outside `bart()` now stops with an error. The offset was ignored without a message, so the model was fitted as if it was not there. Models with groups do use the offset.
* The help page of `calc.interaction()` says what a smaller `k` does. In 800 simulated datasets, `k = 1` made curves less flat than the default, but not enough, and seemed to raise false findings. So the default settings stay the same.
* New guide `vignettes/sensitivity.Rmd`: how to check whether a result depends on the seed and on `k`, and how much data a curve rests on. In its simulated example, the ranking is right and stable, but the size at the ends of the curve is wrong.
* New validation report, `simulation/validation_report.md`, with three new simulation studies: a smaller `k`, how much data a curve rests on, and two modifiers at once. The scripts and small result tables are in `simulation/reliability`. The README says to look at the top three pairs, because with two equally strong modifiers, the first place usually went to the same one.

# bits 0.5.0

This version helps with many predictors, and with questions about what changes a treatment effect. The default settings have not changed, and models that ran before give the same scores, apart from the small differences between runs that models with groups can have. Only a formula with more than one `bart()` term now stops.

* Fits with many predictors need much less memory and time. The scores, rankings and shares have not changed. With 100 predictors, 1,000 rows and 4,000 draws, scoring needed 207 MB of extra memory instead of 737 MB in our test, and `summary()` 272 MB instead of 1,785 MB. `compare_rankings()` finds the places of the average scores much faster.
* `fit_interaction()` and `calc.interaction()` have a new option `pairs_with`, such as `pairs_with = "treatment"`. Only the pairs with that predictor are then scored, which needs much less memory with many predictors. The model and the scores of these pairs stay the same, but rankings are then among these pairs only. The tables and plots say so. With `categories = "separate"`, two categories of the same variable, such as two arms of a treatment, are then not scored as a pair.
* New function `restrict_pairs()`. It ranks only the pairs with chosen predictors in a fit that you already have, such as `restrict_pairs(fit, "treatment")`. The scores stay the same, and no model is fitted.
* `fit_interaction()` and `calc.interaction()` have two new options for the model. `adapt_delta` can reduce divergent transitions in models with groups, which are common with few events. `k` sets how strongly the trees are shrunk. Without them, the models are the same as before. `compare_rankings()` says if two fits differ in them.
* `plot(fit, type = "chains")` shows the average score of the highest pairs in each chain, so you can see whether the chains agree.
* With `categories = "separate"`, a category can again have the same name as a column. If `data` has a column `site.A` next to category `A` of `site`, the category is now called `site[A]`. Version 0.4.2 stopped with an error.
* A formula with more than one `bart()` term, such as `y ~ bart(x1 + x2) + bart(x3)`, now stops with an error. Only the first term was checked, so the outcome could be a predictor in the second. The model put the predictors of all terms into the same trees, so `y ~ bart(x1 + x2 + x3)` is the same model.
* A model without groups can now have as many predictors as rows, or more. With a numeric outcome, it stopped with the error "sigma estimate is NaN". The prior for the noise then starts from the standard deviation of the outcome, as in the BART package. With so few rows, expect to miss real interactions: see the limits on the help page of `calc.interaction()`.
* The README and the help page of `calc.interaction()` say how reliable the rankings are for yes/no outcomes and for several visits per patient, from a new simulation with 3,000 datasets. The main advice: add `(1 | patient)` if a patient has several rows, and count the events of a yes/no outcome. The scripts and the summary table are in `simulation/outcomes`.
* The help page of `plot()` says that longer chains hardly make the curves of the shape plot less flat. In 200 simulated datasets, chains 10 times as long improved R-hat, but changed neither the size of the curves nor the reliability of the intervals by much. The default settings stay the same. The scripts and the summary tables are in `simulation/reliability`.
* `compare_rankings()` stops if a predictor has the same name in both fits but stands for something else, such as a category in one and a column of the data in the other.

# bits 0.4.2

Three kinds of input that could give misleading scores now stop with a clear message before the model is fitted. The scores of other models have not changed.

* The outcome can no longer also be a predictor, as in `y ~ x1 + x2 + y`. This also holds for a term outside `bart()`, such as `I(y^2)` or `(1 + y | clinic)`. A `.` in the formula still means all columns except the outcome. A predictor with exactly the same values as the outcome is rejected too, but a rescaled or rounded copy is not noticed.
* The outcome must have at least two different values in the rows that the model uses. Before, rows with missing predictor values could take all the rows with one outcome value with them. The model was then fitted to a constant outcome, sometimes with all scores 0 and no warning. In the same way, an outcome with the values 0, 1 and 2 can no longer turn into a yes/no outcome because all rows with a 2 are left out.
* Two predictors, or two pairs, can no longer get the same name. For example, with `categories = "separate"`, category `A` of `site` is called `site.A`, which can also be the name of a column. A column name that occurs twice in `data` is rejected if the formula uses it.

# bits 0.4.1

Only the README and the help pages have changed. The code, the scores and the defaults are the same as in version 0.4.0.

* The README is more precise about when a linear mixed model does better than `bits`. For U-shaped interactions, a model with squared terms found the real pair more often. The old text could be read as if `bits` were always better with curved effects.
* The README and the help page of `summary()` say how often the highest pair was not clearly ahead in the simulation study.
* The help page of `diagnose_interactions()` gives R-hat values from the study, and the help page of `plot()` says where the intervals of the shape plot were least reliable.

# bits 0.4.0

* New function `compare_rankings()`. It shows whether two fits, such as the same model with two seeds, rank the pairs in the same way: the highest pair of each fit, the largest change in the share of first places, and how many of the top pairs are in both.
* New function `compare_pairs()`. It shows how much higher one pair scores than another, and in how many posterior draws. The difference is taken within each draw, which overlapping intervals in a plot cannot show.
* New function `diagnose_interactions()`. It shows whether the chains agree on the scores of the highest pairs, and how exact the average scores are. It needs the package `posterior`, which is optional.
* `fit_interaction()` has a new option `keep_trees = FALSE`. The fit then leaves out the trees and the predictor table, so it needs much less space. The scores are the same, but the shape plot and `tree_summary()` need a fit with trees.
* The help pages and the README report a new simulation study with 12,400 datasets, most of them about what changes the effect of a treatment. `bits` found the real interaction in most settings, but showed it as too small.
* The help page of `calc.interaction()` recommends `(1 + treatment | clinic)` if a treatment effect may differ between clinics, with results from the study, and explains the warning that `stan4bart` then shows.
* `summary()` and printing a fit now say when the ranking needs a second look: when no pair scored above 0 in some draws, when several pairs tied for first or share the highest average score, and when the pair with the highest average score is not the one that ranks first most often. The numbers in the table have not changed.
* `plot(fit, type = "shape")` asks for a `pair` if no pair scored above 0, or if several pairs share the highest average score, instead of drawing the first pair.
* A fit now records what you need to understand it later, in `info`: package versions, the type of outcome, the units of the scores, the number of rows left out, warnings during the fit, and which predictors each score belongs to. Printing a fit shows the units and any problems. Fits saved with version 0.3 can still be used.
* `fit_interaction()` reports divergent transitions, a sign of sampling problems in models with a term outside `bart()`. `stan4bart` records them but gives no warning.
* Wrong settings now stop with a clear message before the model is fitted: `power`, `base` and `n_trees`, a formula without an outcome, `data` that is not a data frame, and an outcome with only one value. Before, `n_trees = 1.5` was accepted without a message, and so were two values for `power` in models with groups.
* Models with a term outside `bart()` can now use a function that you defined inside another function, such as `y ~ my_function(x1) + bart(x2 + x3)`. The scores have not changed.
* If a predictor with more than two categories is in the highest pair, a note under the ranking now warns that such pairs can rank unusually high even without an interaction.
* The help pages no longer recommend 40 chains for final results. They explain when longer chains help and when more chains help, with the results of our simulation. The defaults have not changed.
* If a fit from version 0.3 does not say which draws belong to which chain, `first_se` is now missing instead of possibly wrong.
* Printing a fit explains what `first_se` means, and when to use longer chains or more chains.
* Plots and printed fits call their intervals posterior intervals, because in our simulations they often missed the true score.
* Scoring and `summary()` are faster. The scores and ranks are exactly the same.
* The shape plot and the heatmap need less memory and time, above all with many predictors. The plots look the same.

# bits 0.3.0

* New function `fit_interaction()`. It gives the same scores as `calc.interaction()` and also keeps the fitted trees, so the result can be saved and opened again later.
* `calc.interaction()` and `fit_interaction()` have new options for the number of chains, warm-up draws, kept draws and cores, and for the seed. The defaults have not changed.
* `summary()` of a fit gives a table of all pairs: the average score, its interval, and the share of posterior draws in which the pair ranks first or in the top 3. The column `first_se` gives the standard error of the share of first places, and warns when a new fit could rank the pairs differently.
* The help pages recommend 40 chains for final results. In two simulations, this made the ranking more repeatable than the default of 4 chains, but it did not clearly find the real pair more often.
* A categorical predictor is now scored as one variable, such as `site : x1`, instead of one category at a time, such as `site.B : x1`. This changes the columns that `calc.interaction()` returns for such data. Use `categories = "separate"` for the scores of version 0.2.0.
* `plot()` of a fit draws the highest pairs with their intervals, a heatmap of all pairs, or the shape of one interaction: how its value changes with the two predictors. The plots use the `ggplot2` package, which is now installed with `bits`.
* New function `tree_summary()`. It shows how large the trees are, how often each predictor is used, and which pairs the trees combine.
* Scoring is faster, above all with many rows or predictors. The method has not changed.
* The help page of `summary()` reports how the ranking did in 900 simulated datasets with 4, 10 or 20 predictors. Pairs with a predictor that has many categories often came first even when nothing interacted, and comparing with shuffled data did not solve this.
* Column names that need backticks in a formula, such as `` `x 2` ``, no longer stop with an error.

# bits 0.2.0

* The SHAP interaction values are now computed in C++ inside `bits`, instead of by the Python package `shap`. The method and the scores are unchanged: on 13 saved test cases, the new code matches the Python scores to within 1e-10.
* `calc.interaction()` is faster. On 6 simulated datasets with 200 rows, 10 predictors and a random effect, a call took about 4 seconds on average instead of 66 (6 calls at once on one Mac).
* `bits` no longer needs Python, so nothing is downloaded the first time you score a model. The R packages `reticulate` and `dplyr` are no longer needed either.
* Installing `bits` from GitHub now needs a C++ compiler. See the README.

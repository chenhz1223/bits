# Validation report for bits 0.6

This report says what we tested, what failed, and what we did not test. All data were simulated. The rules of studies A
and C were fixed before their first fit. Studies A to C used bits 0.5.0, because version 0.6 does not change the model,
the scores or the defaults.

## In short

* **Finding a modifier works better than measuring it.** `bits` usually found which characteristic of the patients
  changes a treatment effect, but not reliably when the change was weak and there were only 400 patients. The curves were
  too flat in every setting, above all U-shapes.
* **A smaller `k` is no repair.** `k = 1` failed two of its five rules, so the default stays at 2.
* **Many patients do not guarantee a correct curve.** `treatment_support()` therefore shows counts and gives no label
  such as "reliable".
* **A second modifier did not hide the first,** but the first place of the ranking usually went to the threshold,
  although the U-shape was equally strong. Look at the top three pairs.
* **Averages over a region have no intervals in version 0.6,** because 95% intervals were misleading in study C.

## What was run

| Study | Question | Fits | Failed fits | Seconds per fit, median (range) | Total time |
|---|---|---|---|---|---|
| Reliability (version 0.4) | Is the right pair found, with the right curve? | 17,200, for 12,400 datasets | 0 | not summarized here | 14.5 hours |
| Longer chains (version 0.5) | Do longer or more chains repair flat curves? | 600 | 0 | not summarized here | about 7 hours |
| A: `k` | Does weaker shrinkage repair flat curves? | 2,400, for 800 datasets | 0 | 28.6 (8.8 to 76.9) | 2 hours 6 minutes |
| B: support | Do patient counts show where a curve is right? | no new fits, 8,200 saved ones | 0 | none | not recorded |
| C: two modifiers | Does a second modifier hide the first? | 400, for 200 datasets | 0 | 37.6 (21.2 to 80.2) | 34 minutes |

The fits ran in parallel on one Mac, so a single fit can be faster than shown. Studies A and C used 4 chains with 1,000
warmup and 1,000 kept draws. Their datasets have 10 predictors, a randomized 0/1 treatment, 20 clinics and a numeric
outcome with noise of 1. The model was `y ~ bart(...) + (1 + trt | clinic)`.

**Size** is the size of the estimated curve compared with the true one: 1 is correct, and 0.4 means much too flat.
**Coverage** is the share of points of the true curve inside their 95% interval. **Weak** and **strong** mean that the
treatment effect varies between patients by a standard deviation of 0.35 or 0.7 because of the modifier.

## Earlier results: finding and drawing one modifier

The table has the ranges over eight settings per shape, with 400 or 1,000 patients, weak or strong changes, and
correlation 0 or 0.6 between predictors. There were 200 datasets per setting. All 62 settings, also those with a
characteristic of the clinic and with a factor, are in [summary_reliability.csv](reliability/summary_reliability.csv).

| Shape | Real pair first | Size, median | Coverage, mean |
|---|---|---|---|
| Straight line | 62% to 100% | 0.30 to 0.86 | 82% to 90% |
| Levels off | 78% to 100% | 0.43 to 0.93 | 84% to 91% |
| Threshold | 76.5% to 100% | 0.49 to 0.94 | 84% to 96% |
| U-shape | 39% to 100% | 0.09 to 0.66 | 57% to 77% |

Chains 10 times as long did not make the curves less flat. The average size changed by 0.01 or less in all five settings
tested, with 40 datasets each.

## Study A: a smaller `k`

Each dataset was fitted with `k` = 1, 2 (the default) and 3. There were 100 datasets per setting with a
modifier, and 200 without.

| Setting | Average size, `k` = 1 / 2 / 3 | Coverage, `k` = 1 / 2 / 3 | Real pair first, `k` = 1 / 2 / 3 |
|---|---|---|---|
| Strong U-shape, 400 patients | 0.49 / 0.36 / 0.22 | 69% / 65% / 50% | 95% / 95% / 91% |
| Weak U-shape, 1,000 patients | 0.49 / 0.42 / 0.32 | 69% / 73% / 69% | 85% / 86% / 83% |
| Strong U-shape, 1,000 patients | 0.71 / 0.67 / 0.60 | 74% / 75% / 74% | 100% / 100% / 100% |
| Strong threshold, 1,000 patients | 0.97 / 0.93 / 0.89 | 98% / 95% / 90% | 100% / 100% / 100% |

A false finding means that some pair ranked first in more than half of the draws, although no modifier exists.

| Without a modifier | False findings, `k` = 1 | `k` = 2 | `k` = 3 |
|---|---|---|---|
| 400 patients | 9.5% (95% interval 6% to 14%) | 6% (3% to 10%) | 2.5% (1% to 6%) |
| 1,000 patients | 11% (7% to 16%) | 8.5% (5% to 13%) | 8% (5% to 13%) |

| Rule for `k` = 1 | Result |
|---|---|
| Size rises by at least 0.10 in two of the three U-shapes | **Failed.** Only in one |
| At most 10% false findings | **Failed.** 11% with 1,000 patients, but the interval includes 10% |
| Real pair first at most 5 points less often | Held with at most 1 point, but the 95% interval reaches 7.4 points for the weak U-shape |
| Coverage at most 5 points lower | Held with at most 4 points, but the 95% interval reaches 6.4 points for the weak U-shape |
| Median size of the threshold between 0.80 and 1.25 | Held. 0.96 |

It is not certain that `k = 1` itself raises false findings. On the same datasets, it added 11 and removed 4 with 400
patients, and added 10 and removed 5 with 1,000. Neither difference is clear on its own.

## Study B: do patient counts show where a curve is right?

This study describes saved fits and had no pass rule. The table shows the coverage of the SHAP intervals in the
reliability study. "Middle" is within 1 standard deviation of the mean of the modifier, and "ends" are more than 2 away.

| Part of the curve | Patients in the smaller arm, median | Levels off | Straight line | U-shape |
|---|---|---|---|---|
| Middle, 400 patients | about 133 | 88% | 92% | 57% |
| Ends, 400 patients | 3 | 91% | 43% | 21% |
| Middle, 1,000 patients | about 336 | 90% | 90% | 72% |
| Ends, 1,000 patients | 9 to 10 | 94% | 63% | 55% |

So few patients are a warning, but many are no guarantee. At the same end of the same setting, datasets with fewer
patients there had lower coverage for U-shapes: 14% against 25% with 400 patients, and 51% against 58% with 1,000. For
straight lines, it was 36% against 46%, and 61% against 65%. For curves that level off, there was hardly a difference. We give no cutoff for a sufficient number of patients.

## Study C: two modifiers

There were 100 datasets with 1,000 patients for each correlation. Each was fitted with a weak U-shape alone, and again
with a weak threshold in a second characteristic added.

| Rule | Correlation 0 | Correlation 0.6 | Result |
|---|---|---|---|
| Both real pairs in the top three in at least 80% | 93% | 92% | Held |
| U-shape in the top three, alone / with the second: at most 10 points lower | 98% / 93% | 99% / 95% | Held, but the 95% intervals of the loss reach 9.9 and 9.3 points |
| At most 10% false findings, alone / with the second | 3% / 0% | 4% / 1% | Held |
| Average size of the U-shape, alone / with the second: change of at most 0.10 | 0.42 / 0.43 | 0.39 / 0.40 | Held |

With both modifiers present, the U-shape ranked first in only 9% and 7% of datasets, and the threshold in 91% and 92%.
Both were equally strong, but `bits` drew the threshold at about 0.88 of its true size and the U-shape at only about 0.4.
So the first place does not show which effect is really larger.

### Averages over a region

`contrast_by_region()` averages the difference between treatments over the patients in a region. Study C tested 95%
intervals for such averages, with its own code and nearly the same regions. The table shows how often they contained the
true average.

| Modifier | Within 1 SD of the mean | 1 to 2 SD away | More than 2 SD away |
|---|---|---|---|
| U-shape, all four groups | 38% to 52% | 82% to 90% | 27% to 55% |
| Threshold, correlation 0 | 98% | 96% to 98% | 98% to 99% |
| Threshold, correlation 0.6 | 77% | 94% to 95% | 78% to 86% |

With correlated predictors, the regions of the threshold also contain part of the U-shape. This may explain the lower
numbers in the last row, but we did not test it. The function shows the averages without intervals and says that strong
changes often look too small.

## Did the chains mix well?

Often not. This is a limitation of the default settings, and `diagnose_interactions()` shows it for your own fit.

| R-hat above 1.1 for the pair of the U-shape or threshold and the treatment | `k` = 1 | `k` = 2 | `k` = 3 |
|---|---|---|---|
| Strong U-shape, 400 patients | 69% | 36% | 28% |
| Weak U-shape, 1,000 patients | 50% | 38% | 33% |
| Strong U-shape, 1,000 patients | 49% | 30% | 32% |
| Strong threshold, 1,000 patients | 6% | 0% | 1% |

In study C, R-hat of the U-shape was above 1.1 in 45% of all fits. Some pair was above 1.1 in 93% of the fits of study C
and in 73% of study A. Divergent transitions occurred in 4% of the fits of study A and in 2% of study C. We kept all
these fits in the results.

## Checks of the package

* **Version 0.5.0 against the new version:** 81 of 82 small inputs with fixed seeds gave identical results. The other
  one uses `offset()` without other terms outside `bart()`. Version 0.5.0 ignored it silently, and the new version stops.
* **Saved fits:** fits from versions 0.4.0 and 0.5.0 work with the new functions. Fits from 0.3.0 stop with a message.
* **Memory:** for 2,000 rows, 10 predictors and 4,000 draws, fitting and scoring needed about 575 MB in both versions.
  `contrast_by_region()` needed 357 MB, against 277 MB for only opening the fit.

## What we did not test

* Real data, treatments that were not randomized, and treatments with more than two levels.
* Yes/no outcomes and several visits per patient in studies A to C. An earlier study of the ranking is in
  [outcomes](outcomes).
* Other sample sizes, modifiers that are not normally distributed, more than two modifiers, and interactions of three
  predictors.
* Whether `k = 1` is better for other kinds of data.
* Whether another method would give usable intervals for the averages of regions.

## Files

The scripts and tables are in [reliability](reliability).

| Study | Scripts | Tables |
|---|---|---|
| A | `k_study.R`, `summarize_k_study.R` | `k_study_settings.csv`, `k_study_regions.csv`, `k_study_changes.csv`, `k_study_false_findings.csv` |
| B | `local_support.R` | `support_regions.csv` |
| C | `two_modifiers.R`, `summarize_two_modifiers.R` | `two_modifiers_groups.csv`, `two_modifiers_regions.csv`, `two_modifiers_changes.csv` |

All except `summarize_two_modifiers.R` also need `reliability.R`, and A and C need `direct.cpp`. The scripts that fit models
stop unless bits 0.5.0 is installed, because the studies used that version. Study B reads the saved fits of the reliability
study, the longer chains and study A, which are too large for this repository. Two larger tables,
`support_comparison.csv` and `two_modifiers_averages.csv`, are not here either. The scripts write them.

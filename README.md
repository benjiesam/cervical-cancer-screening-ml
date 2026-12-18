# What actually predicts a positive cervical biopsy? A nested cross-validation study

The Kaggle *Cervical Cancer Risk Classification* data invite a classifier with impressive accuracy. That number is misleading for two reasons. With 55 positive biopsies among 858 patients (6.4%), predicting "negative" for everyone already scores 93.6%. And most of the real signal comes from three screening examinations (Schiller, Hinselmann, cytology) that sit on the clinical path to the biopsy itself; Schiller alone flags 48 of the 55 positives.

This project asks the question that matters for screening: **how much can the patient questionnaire predict on its own, and do the 30+ risk factor variables add anything once the screening tests are known?**

## Short answer

| Feature set | Model | ROC AUC | PR AUC (chance 0.064) | Scaled Brier |
|---|---|---|---|---|
| A. Questionnaire risk factors | Random forest | 0.65 | 0.11 | 0.01 |
| B. A + Dx variables | Random forest | 0.69 | 0.15 | 0.04 |
| C. B + screening tests | Elastic-net logistic | 0.93 | 0.63 | 0.53 |
| C. B + screening tests | Random forest | 0.96 | 0.60 | 0.51 |
| D. Screening tests only (3 variables) | Elastic-net logistic | 0.92 | 0.61 | 0.53 |

Means over 10 repeats of 5-fold nested cross-validation. Min to max ranges across repeats are in `output/tables/metrics_table.csv`.

1. **The questionnaire alone is close to useless for individual prediction.** AUC 0.61 to 0.65 and a scaled Brier score near zero: about 1% improvement over predicting the base rate for everyone. Its decision curve sits on the "refer nobody" line above a 10% risk threshold.
2. **The best model is the Schiller test.** At every risk threshold from 5% to 20%, the elastic net on the three screening tests (set D) makes exactly the same decisions as "refer if Schiller is positive": sensitivity 0.873, specificity 0.968. Adding the 33 other variables (set C) changes the elastic-net AUC by +0.010 (95% bootstrap CI −0.013 to 0.039), PR AUC by +0.018 (−0.028 to 0.048) and the Brier score by nothing. The random forest gains some ranking ability (AUC +0.049, CI 0.014 to 0.091) but no PR AUC, no better Brier score and no extra net benefit.
3. **SMOTE does not help and wrecks calibration.** With oversampling applied correctly (inside the inner tuning folds only), discrimination was no better (AUC −0.018 relative to no SMOTE, CI −0.052 to 0.012) and the mean predicted risk was 44% against a true rate of 6.4%. SMOTE also produces fractional values for binary variables, which have no real-world meaning.
4. **The questionnaire model's "important" variables are fragile.** Genital herpes (1 patient, positive) was kept in 74% of folds and hepatitis B (1 patient, negative) in 64%. The strongest protective signal is *not answering* the contraception questions (108 patients, 0 positives): a data collection artefact, not biology.

## Design

- **Four nested feature sets** separate what is known from a questionnaire (A), from the recorded `Dx` variables (B), and from the screening examination (C, D). Comparing C with D tests whether risk factors add value.
- **Nested cross-validation.** Outer loop: 10 repeats of 5 folds, stratified on the outcome. Elastic net: α ∈ {0.5, 1} and λ tuned by stratified inner 5-fold binomial deviance. Random forest: `mtry` and `min.node.size` tuned by out-of-bag Brier score. Tuning, imputation and scaling only ever see the outer training fold.
- **SMOTE done properly.** Synthetic cases are generated inside each inner training fold and never enter the data used to score a tuning value, then generated once more on the full outer training fold for the final fit. An earlier draft applied SMOTE before inner tuning (with unstratified inner folds); that version overstated the AUC penalty from SMOTE more than threefold (0.06 rather than 0.018).
- **Grouped folds.** 43 rows are exact duplicates of another row; identical rows always go to the same fold so no model is tested on a copy of a training row.
- **Metrics that respect a 6.4% prevalence.** No accuracy. PR AUC, Brier score, calibration slope and intercept, sensitivity, specificity and predictive values at fixed thresholds (`threshold_metrics.csv`), and decision curve net benefit.
- **Uncertainty.** Model comparisons use a stratified patient-level bootstrap (2,000 resamples): on each resample the metric is computed within every CV repeat and averaged. The interval reflects which patients were sampled but not refitting variability, so it is somewhat too narrow.
- **Missingness is modelled.** The STD, contraception, IUD, pregnancy and partner question blocks each get a missing indicator before median imputation. The two "time since STD diagnosis" columns (92% missing, defined only for diagnosed patients) and two constant columns are dropped.

## Figures

| | |
|---|---|
| ![](output/figures/fig1_discrimination.png) | ![](output/figures/fig3_decision_curve.png) |
| ![](output/figures/fig2_calibration.png) | ![](output/figures/fig4_selection_stability.png) |

## Screening test accuracy in the raw data

| Test | Sensitivity | Specificity |
|---|---|---|
| Schiller | 0.873 | 0.968 |
| Hinselmann | 0.455 | 0.988 |
| Cytology | 0.327 | 0.968 |

## Limitations

- **55 events.** Set A has 29 candidate predictors, fewer than 2 events per variable. All estimates are noisy.
- **No external validation.** One hospital, one period. Transport to another population is unknown.
- **Verification and incorporation bias are possible.** The data do not say why each patient was biopsied or whether the pathologist knew the screening results. If either was influenced by the screening tests, sets C and D partly measure that clinical pathway, so their apparent accuracy is an upper bound.
- **The `Dx` columns are undocumented.** Whether they are earlier diagnoses or findings from the same visit is not stated in the data source, so set B is labelled by column name rather than given a clinical meaning.
- **Bootstrap intervals ignore refitting variability** (see Design). A corrected resampled t-test (Nadeau and Bengio, 2003) would be a natural complement.
- Self-reported sexual history, with whole sections declined by some patients.

## Data

`data/kag_risk_factors_cervical_cancer.csv`: 858 patients, 36 columns, missing values coded `?`. Distributed on Kaggle as *Cervical Cancer Risk Classification*; originally donated to the UCI Machine Learning Repository as *Cervical Cancer (Risk Factors)* under CC BY 4.0, collected at Hospital Universitario de Caracas, Venezuela.

Fernandes, K., Cardoso, J. S., & Fernandes, J. (2017). Transfer learning with partial observability applied to cervical cancer screening. In *Pattern Recognition and Image Analysis: IbPRIA 2017*, Lecture Notes in Computer Science 10255, 243–250. Springer. https://doi.org/10.1007/978-3-319-58838-4_27

MD5 of the file used: `47f4cde87fb017ae0944847cb1c36fc4`.

## Reproduce

Requires R (tested on 4.3.3).

```r
install.packages(c("dplyr", "tidyr", "recipes", "glmnet", "ranger",
                   "themis", "ggplot2", "patchwork", "scales"))
```

```bash
Rscript R/run_all.R   # about 4 minutes on 2 cores; seeded and reproducible
```

| File | Purpose |
|---|---|
| `R/00_functions.R` | Data preparation, grouped stratified folds, models, inner-fold SMOTE, metrics written from scratch |
| `R/01_nested_cv.R` | Nested cross-validation; writes `output/tables/metrics_*.csv` and `threshold_metrics.csv` |
| `R/02_figures_and_inference.R` | Figures, bootstrap comparisons, variable selection stability |
| `R/run_all.R` | Runs everything and records `output/sessionInfo.txt` |

On Windows the repeats run serially; results are identical, only slower.

## AI use

I used AI coding tools (Claude, by Anthropic) to write much of the R code and this README, and I checked each result against the data myself.

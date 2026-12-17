# OPERATE | Development and internal validation of model 4A

**[Open the research calculator](https://operate-4a.dpbaars.chatgpt.site)** · [Model and bootstrap code](analysis/SEH_560_beoordeeld_20261215/models.R) · [Frozen R scorer](analysis/SEH_560_beoordeeld_20261215/operate_4A.R) · [Single-predictor report](reports/OPERATE_SEH_univariable.pdf)

Model 4A estimates whether **definitive symptomatic gallstone disease explains the abdominal pain at the first emergency department (SEH) presentation after bariatric surgery**. Confirmation can occur later in the same episode. The intended assessment follows examination and initial blood tests. The registry cannot establish that results always preceded imaging. External validation is pending. A low score cannot exclude internal herniation or establish safe discharge.

## Why four predictors?

We prioritised **age, right upper quadrant (RUQ) tenderness on examination, total bilirubin and ALT** before comparing model performance. Age was recorded for everyone. Tenderness identifies where palpation elicits pain, while bilirubin and ALT provide complementary information about biliary obstruction and liver injury. We considered clinical relevance, completeness, overlap and observed univariable associations. We had already reviewed outcomes and did not use a p-value cutoff to choose predictors.

**Why stop at four?** Each input required one slope. We used the [Riley et al. sample size method (BMJ 2020)](https://doi.org/10.1136/bmj.m441) with each model’s observed case fraction, an assumed Nagelkerke R² of 0.15 and target shrinkage of at least 0.90. The [calculation](analysis/SEH_560_beoordeeld_20261215/panels.R) also limited expected optimism in R² to 0.05 and targeted a margin of error of five percentage points for the outcome proportion.

| Model | Complete records (cases) | Estimated minimum | Difference |
|---|---:|---:|---:|
| 4A · four predictors | 463 (71) | 397 | 66 above |
| 5A · adds patient-reported RUQ pain | 432 (67) | 494 | 62 below |

Adding reported pain left **31 fewer patients** with a score. In the same 432 patients, the optimism-corrected AUC increased by 0.008 (paired 95% CI −0.006 to 0.040). We retained 4A for wider coverage and lower complexity given the uncertain gain. These sample sizes depend on the assumed predictive strength. At an assumed R² of 0.10, even 4A would require 606 patients. The calculations do not account for earlier predictor selection.

## Start here

| Your goal | What you need |
|---|---|
| Check the published equation | Base R and the public scripts. Run the synthetic test below. |
| Reproduce model development and internal validation | Base R and the authorised frozen cohort. Start at [step 4](#step-4-development-and-internal-validation). |
| Reproduce the earlier design work or the later analyses | See [other analyses](#other-analyses) for additional inputs and dependencies. |
| Evaluate 4A in an independent cohort | Apply the frozen scorer unchanged. Keep outcomes separate until scoring is complete. |

Run commands from the **repository root**. Use a fresh checkout for each reproduction because the scripts replace prior outputs. The historical analysis used R 4.6.1 on Apple silicon, macOS, with a UTF-8 locale. Commands below use a POSIX shell.

```sh
a=analysis/SEH_560_beoordeeld_20261215
Rscript --vanilla "$a/verify_4A.R"
```

The test checks six synthetic examples and handling of missing and invalid values. To score in R, supply numeric columns in these units.

```r
source("analysis/SEH_560_beoordeeld_20261215/operate_4A.R")
operate_4A(data.frame(age_years = 50, ruq_tenderness = 1,
                      bilirubin_umol_L = 16, alt_U_L = 32))
# Expected probability 0.539253683574196
```

Use age in years, right upper quadrant (RUQ) tenderness on palpation (1 present, 0 documented absent), total bilirubin in µmol/L and ALT in U/L. Use `NA_real_` for unknown findings. Missing or invalid inputs leave the probability unavailable. [Offline calculator](analysis/SEH_560_beoordeeld_20261215/OPERATE_4A_calculator.html) uses the same coefficients.

## Step 4. Development and internal validation

Obtain the **adjudicated 560-patient RDS** through the study team’s approved secure process. The public workflow begins after clinical review and text coding. It contains no patient records. Preserve the file bytes and row order. The expected MD5 is `6447dad6a9249695d9ddd6a19aaba792`.

```text
outputs/SEH_560_beoordeeld_20261215/prive/SEH_560_beoordeeld.rds
```

The script verifies the identity and order of records across `indexoverzicht`, `cohort`, `celstatus` and `lab_status`. The binary outcome is `gallstone_related_disease`. It counts confirmed cases as 1 and patients without confirmed symptomatic disease as 0. A control may have no definitive alternative diagnosis.

```sh
set -e
a=analysis/SEH_560_beoordeeld_20261215
Rscript --vanilla "$a/models.R"
Rscript --vanilla "$a/verify_4A.R" --results
```

[models.R](analysis/SEH_560_beoordeeld_20261215/models.R) fits unpenalised logistic regressions on observed complete inputs, without imputation. It divides age by 10 and takes base-2 logarithms of both laboratory values. RUQ tenderness is distinct from reported RUQ pain. The intercept and four slopes for the frozen model are in the **available / 4A** rows of `coefficients.csv`.

| Analysis | Patients | Cases | Interpretation |
|---|---:|---:|---|
| Eligible cohort | 560 | 81 | First SEH episode per person after adjudication |
| Common sample | 432 | 67 | Paired comparisons of 4A, 4C (pain replaces age) and 5A (pain added to 4A) |
| Available 4A | 463 | 71 | Final development fit and primary validation |
| Unscored by 4A | 97 | 10 | At least one required input unavailable |

**Bootstrap.** Seed 20261216. The script draws 1,000 unstratified patient samples with replacement for the shared comparison, then 1,000 for available 4A. Keep this order to preserve the random draws. For each specification it subtracts mean bootstrap optimism (performance in the resample minus performance of that refit in the original sample) from apparent performance. The bootstrap conditions on fixed specifications. It does not repeat the earlier outcome-informed shortlisting.

**Where to check.** Under `outputs/SEH_560_beoordeeld_20261215/models/`, inspect `performance.csv`, `coefficients.csv`, `paired.csv`, `diagnostics.csv` and `bootstrap.csv`. The [verification script](analysis/SEH_560_beoordeeld_20261215/verify_4A.R) checks the frozen 4A estimates to numerical tolerance.

| Available 4A metric | Apparent | Optimism-corrected | Approximate 95% interval |
|---|---:|---:|---|
| AUC | 0.830 | 0.821 | 0.772–0.876 |
| Brier score | 0.095 | 0.099 | 0.079–0.115 |
| Calibration slope | 1.000 | 0.958 | — |
| Calibration-in-the-large | 0.000 | 0.007 | — |

AUC and Brier intervals shift training percentiles by the mean optimism. Coefficient intervals use bootstrap percentiles. The separate descriptive out-of-bag AUC (0.817) uses each patient’s mean probability across refits that omitted them.

## Other analyses

Use the same root and shell variable `a`. For each stage below run `Rscript --vanilla "$a/filename.R"` in the order shown. Steps 1–3 document design decisions and are independent of the step 4 execution.

| Step | Scripts in order | Inputs and outputs |
|---|---|---|
| Shortlist and single predictors | [top20.R](analysis/SEH_560_beoordeeld_20261215/top20.R) (optional), [u1.R](analysis/SEH_560_beoordeeld_20261215/u1.R) | Alongside the cohort’s `prive/` directory, provide `Top20_SEH_invoer.csv` (MD5 `b48520998d61fca459a2fbce2fb5b23b`) or regenerate it with `top20.R` from the authorised `Overzicht.csv`. U1 adds Murphy’s sign and writes `univariable/`. |
| 1–3. Feasibility | [riley.R](analysis/SEH_560_beoordeeld_20261215/riley.R), [panels.R](analysis/SEH_560_beoordeeld_20261215/panels.R), [missing_panels.R](analysis/SEH_560_beoordeeld_20261215/missing_panels.R) | After U1, use `pmsampsize` **1.1.3**. Review `sample_size/` for assumed model strength, 13 candidate panels and missingness. Imputation scenarios are feasibility bounds only. |
| 5. Risk thresholds | [thresholds.R](analysis/SEH_560_beoordeeld_20261215/thresholds.R) | After step 4. Inspect `s5_counts.csv` for apparent and out-of-bag counts, and `s5_corrected.csv` for corrected metrics. At the exploratory 5% threshold, 4 of 71 scored cases fell below it. |
| 6. Case audit | [case_review.R](analysis/SEH_560_beoordeeld_20261215/case_review.R) | After step 5, with the three additional secure files below. Links definitive diagnoses and operative evidence. Writes `s6_bands.csv` and private case records. The public copy omits assertions describing individual cases from the confidential narrative. |
| 7. Decision curves | [decision_curve.R](analysis/SEH_560_beoordeeld_20261215/decision_curve.R), [decision_plot.R](analysis/SEH_560_beoordeeld_20261215/decision_plot.R) | Uses steps 4–6, including the unscored group in `s6_bands.csv`. Check `s7_curve.csv` and `s7_selected.csv` for net benefit per 100 against investigating all or none. |
| 8. Freeze and verify | [lock_4A.R](analysis/SEH_560_beoordeeld_20261215/lock_4A.R) | After step 7. Compares [coefficient-based scores](analysis/SEH_560_beoordeeld_20261215/score_operate.R) and frozen scores with the original fit. Outputs `s8_*` including synthetic examples and planning scenarios for future validation. |
| 9. Supporting results | [manuscript.R](analysis/SEH_560_beoordeeld_20261215/manuscript.R), [manuscript_figures.R](analysis/SEH_560_beoordeeld_20261215/manuscript_figures.R) | Requires the step 6 private audit and step 7 plot. Builds descriptive tables, out-of-bag ROC, calibration and figures in `models/manuscript/`. |

**Additional secure files for step 6** must be supplied at their original relative paths. For step 7 alone, an authorised copy of the exact step 6 `s6_bands.csv` in the models directory suffices alongside steps 4 and 5.

```text
outputs/SEH_560_20261215/prive/uitkomstaudit.csv
results/first_visit_2026-10-27_v3/outcomes_SEH.csv
OPERATE data/Buikpijn_na_bariatrische_chirurg_export_20260622.csv
```

Keep all inputs, outputs, fitted objects, resampling indices and logs in an approved environment. Do not upload them to GitHub. The scripts check historical file hashes, including some **generated** files. R serialization, numerical libraries or line endings can change byte hashes. If a check fails, retain the new results separately, compare the step 4 numerical checks and environment, and reconcile with the original files through the study team. Do not replace expected hashes to force agreement.

### Additional checks and optional reports

```sh
# After step 4, then step 5 respectively. Use Python 3 with NumPy.
python3 "$a/check_models.py"
python3 "$a/check_thresholds.py"
# After step 7
Rscript --vanilla "$a/verify_4A.R" --results --thresholds --dca
```

- **Arithmetic checks** used Python 3.12 and NumPy 2.3.5. They reconcile the saved bootstrap calculations and paired contrasts without refitting.
- **Figures** used ggplot2 4.0.3, wesanderson 0.3.7, cowplot 1.2.0 and ragg 1.5.2. The earlier U1 figures also use scales and `pdftoppm`.
- **Offline calculator parity** after step 8 uses Node.js and R package jsonlite. Run `node "$a/check_4A.cjs" --parity` locally. Its private input stream must never be logged. The separate `--ui` option uses Playwright and Chrome with synthetic values. Set `CHROME_BIN` to the browser executable if needed.
- **Optional PDFs** use ReportLab, pypdf, Pillow and macOS Arial font paths. Run the corresponding Python script after its analysis, in order as needed — `u1_report.py` (after `u1_figures.R`), `riley_report.py`, `panels_report.py`, `missing_report.py`, `models_report.py`, `threshold_report.py`, `decision_report.py` and `validation_4A.py`. These templates contain study-specific text. Keep generated reports private. The patient-level narrative and manuscript drafting files are excluded.

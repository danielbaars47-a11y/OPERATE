# OPERATE | Single-predictor models for gallstone disease

[Read the 11-page report](reports/OPERATE_SEH_univariable.pdf) · [Analysis code](analysis/SEH_560_beoordeeld_20261215/u1.R) · 15 December 2026

**[Open the OPERATE 4A research calculator](https://operate-4a.dpbaars.chatgpt.site)**

Model 4A combines age, right upper quadrant tenderness, total bilirubin and ALT. The linked calculator uses all four findings together. The linked report evaluates each predictor separately. External validation of 4A is pending. Use the calculator for research only.

**Question.** How well does one finding at the first emergency department (SEH) visit after bariatric surgery predict confirmed symptomatic gallstone disease explaining the presenting abdominal pain?

**Cohort.** One first episode per patient. Clinical review excluded seven of 88 initial cases, leaving **560 patients (81 cases, 479 controls)**. Confirmation could occur later in the same episode.

## What to verify

- **Report p. 1.** Compare right upper quadrant (RUQ) tenderness, RUQ pain and bilirubin in the same 434 patients (68 cases). The separate Murphy sign versus tenderness comparison includes 196 patients (49 cases). Samples overlap. All paired AUC and Brier difference intervals include zero.
- **Pages 2–6.** Each of 21 logistic models uses one observed predictor, with no imputation. Denominators vary. The code defines units, log₂ transformations and reference levels. Pain course uses two contrasts in one model.
- **Validation.** Each model used 1,000 patient bootstrap samples (seed `20261215`). Comparisons share draws. AUC and Brier point estimates include optimism correction. The 95% percentile intervals refer to apparent performance. Calibration and decision curves use out-of-bag predictions.

Candidate selection followed earlier outcome review. Murphy was recorded in 199 patients. Same-day laboratory linkage cannot confirm result availability before imaging. These exploratory models have internal validation only.

## Reproduce the report

The repository contains code and aggregate results. An authorised analyst needs two inputs under `outputs/SEH_560_beoordeeld_20261215/` via secure transfer.

- `prive/SEH_560_beoordeeld.rds` — frozen cohort, checked by MD5
- `Top20_SEH_invoer.csv` — ordered predictor fields and reference estimates for consistency checks

Run from the repository root with R 4.6.1. The [figures](analysis/SEH_560_beoordeeld_20261215/u1_figures.R) use ggplot2, wesanderson, scales and pdftoppm. The [report builder](analysis/SEH_560_beoordeeld_20261215/u1_report.py) uses Python 3, ReportLab, pypdf and macOS Arial font paths.

```sh
dir=analysis/SEH_560_beoordeeld_20261215
Rscript --vanilla "$dir/u1.R"
Rscript --vanilla "$dir/u1_figures.R"
python3 "$dir/u1_report.py"
```

Check `associations.csv`, `performance.csv` and `paired.csv` in the input directory’s `univariable/` subfolder. The cohort checks target the original data. Independent validation requires applying the frozen equations to a separate cohort without refitting.

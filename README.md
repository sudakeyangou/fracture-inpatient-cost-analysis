# Inpatient costs for fractures, 2020–2025

[中文说明](README.zh-CN.md) · [Analysis methods](docs/methods.md) · [Input schema](docs/input-schema.md)

This repository contains the hospital analysis code accompanying the revised fracture manuscript. It studies the final total cost per admission across payment sources for adults aged 50 years or older. The manuscript focuses on thoracolumbar and hip fractures (scope A). The extended cohort (scope B) also includes distal radius, proximal humerus, and pelvis/sacrum fractures.

The original annual and within-procedure comparisons use all available months (full years in 2020–2024 and January–October 2025). The revision also compares January–October discharges across all six years, both in nominal CNY and at January–October 2020 prices. The revised abstract highlights the scope A matched-month nominal result.

## For reviewers

| Step | Code |
| --- | --- |
| Extract encounters and reconcile source totals | [profile_inputs.py](scripts/profile_inputs.py) |
| Define fracture sites, eligibility, and comparable procedures | [screen_two_scopes.py](scripts/screen_two_scopes.py), [clinical_text.py](scripts/clinical_text.py) |
| Summarize case mix and classify documented subtypes | [profile_baseline.py](scripts/profile_baseline.py), [baseline_subtypes.py](scripts/baseline_subtypes.py) |
| Fit overall and same-procedure models, standardize annual means, and run sensitivity analyses | [fit_adjusted_costs.py](scripts/fit_adjusted_costs.py) |
| Refit the matched-month models with and without CPI adjustment and build Tables R4–R6 | [revision_checks.py](scripts/revision_checks.py) |
| Independently check cohort summaries, baseline tables, and model estimates | [verify_two_scopes.py](scripts/verify_two_scopes.py), [verify_baseline.py](scripts/verify_baseline.py), [verify_adjusted_costs.py](scripts/verify_adjusted_costs.py) |
| Independently check Table R5 and two Table S7 analyses in R | [verify_revision.R](scripts/verify_revision.R) |
| Generate manuscript Figure 7 and the original cost figures | [plot_revision_figure.R](scripts/plot_revision_figure.R), [plot_costs.py](scripts/plot_costs.py) |

## Run the code

Use Python 3.12. The dependency versions match the environment used to verify the study results. Create and activate a Python virtual environment, then run the following commands from the repository root.

```sh
python -m pip install -r requirements.txt
python run_analysis.py --check
```

The check uses constructed diagnoses, procedures, and simulated costs. It exercises screening boundaries, standardized predictions for Gamma-log and OLS models, and the matched-month and CPI calculations. It needs no hospital files.

With authorized local access to the three original XLS files, run the complete study pipeline using a separate empty output directory.

```sh
python run_analysis.py --data-dir "<hospital-input-directory>" --run-dir "<empty-output-directory>"
```

The runner extracts data, screens both cohorts, builds baseline tables, fits the models, and checks the outputs. It expects the original study exports and checks the cohort sizes and model families. The principal output folders are under `results/`.

| Output path | Content |
| --- | --- |
| `screening/`, `baseline/` | Screening decisions, descriptive costs, and baseline tables |
| `adjusted/调整后年度费用.csv` | Annual costs for the original periods |
| `adjusted/2025相对2020比较.csv` | Original endpoint comparisons, including the procedure groups |
| `adjusted/稳健性检查.csv` | Original sensitivity analyses, including the Table S7 models |
| `adjusted/各年分析覆盖.csv` | Yearly coverage of the documented-evidence subgroup for Table S8 |
| `revision/hospital_expenditure_sensitivity.csv` | Table R4 comparisons for both scopes |
| `revision/hospital_documentation_by_year.csv` | Table R5 and yearly coverage of recorded osteoporosis and low-energy injury |
| `revision/hospital_flow_by_year.csv` | Table R6 screening counts and insufficient-information percentages |
| `revision/price_index_Jan_Oct.csv` | Chained national all-items CPI, with January–October 2020 equal to 100 |

Add `--figures` to the Python command for the two original Chinese-language cost figures. They use an installed Simplified Chinese font or a font file specified in `FRACTURE_PLOT_FONT`.

### R checks and manuscript Figure 7

Use the same local run directory from the Python command. The verification script uses base R. Figure 7 requires `ggplot2`, `patchwork`, `scales`, and `ragg`, plus Cairo support for PDF output. The R scripts were checked with R 4.6.1.

```sh
Rscript scripts/verify_revision.R "<run-directory>"
Rscript scripts/plot_revision_figure.R "<run-directory>"
```

Figure 7 is written to `results/revision/figures/` as PDF, PNG, and TIFF.

## Data access

The repository contains source code, documentation, and synthetic checks. The hospital extracts and the encounter-level outputs are held separately. A full study rerun requires access under the applicable institutional data governance arrangements. Generated artifacts can contain row identifiers, clinical text, and costs. Store the input and output directories on approved infrastructure outside the code checkout.

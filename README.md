# Inpatient costs for fractures, 2020–2025

[中文说明](README.zh-CN.md) · [Analysis methods](docs/methods.md) · [Input schema](docs/input-schema.md)

This repository contains the analysis code for a single-hospital study of inpatient costs among adults aged 50 years or older with fractures at prespecified sites. It covers 2020–2024 in full and January–October 2025. The two nested cohorts cover thoracolumbar and hip fractures (A) and additionally distal radius, proximal humerus, and pelvis/sacrum fractures (B). The outcome is the final total cost per admission in nominal Chinese yuan across payment sources.

## For reviewers

| Step | Code |
| --- | --- |
| Extract encounters and reconcile source totals | [profile_inputs.py](scripts/profile_inputs.py) |
| Define fracture sites, eligibility, and comparable procedures | [screen_two_scopes.py](scripts/screen_two_scopes.py), [clinical_text.py](scripts/clinical_text.py) |
| Summarize case mix and classify documented subtypes | [profile_baseline.py](scripts/profile_baseline.py), [baseline_subtypes.py](scripts/baseline_subtypes.py) |
| Fit overall and same-procedure models, standardize annual means, and run sensitivity analyses | [fit_adjusted_costs.py](scripts/fit_adjusted_costs.py) |
| Independently check cohort summaries, baseline tables, and model estimates | [verify_two_scopes.py](scripts/verify_two_scopes.py), [verify_baseline.py](scripts/verify_baseline.py), [verify_adjusted_costs.py](scripts/verify_adjusted_costs.py) |
| Generate the adjusted-cost figures | [plot_costs.py](scripts/plot_costs.py) |

## Run the code

Use Python 3.12. The dependency versions match the environment used to verify the study results. Create and activate a Python virtual environment, then run the following commands from the repository root.

```sh
python -m pip install -r requirements.txt
python run_analysis.py --check
```

The check uses constructed diagnoses, procedures, and simulated costs. It exercises screening boundaries and independently checks standardized predictions from both Gamma-log and OLS models. It needs no hospital files.

With authorized local access to the three original XLS files, run the complete study pipeline using a separate empty output directory.

```sh
python run_analysis.py --data-dir "<hospital-input-directory>" --run-dir "<empty-output-directory>"
```

The runner extracts data, screens both cohorts, builds baseline tables, fits the adjusted models, and checks the outputs. It expects the original study exports and checks the cohort sizes and model families. Add `--figures` to render the two Chinese-language cost figures. The figure script uses an installed Simplified Chinese font, or a font file specified in `FRACTURE_PLOT_FONT`.

Outputs are written to `results/screening`, `results/baseline`, and `results/adjusted` within the run directory. The last folder contains `调整后年度费用.csv` (annual costs), `2025相对2020比较.csv` (endpoint contrasts), and `稳健性检查.csv` (sensitivity analyses). Calculations and intermediate output checks are also available in machine-readable form under `intermediate`.

## Data access

The repository contains source code, documentation, and synthetic checks. The hospital extracts and the encounter-level outputs are held separately. A full study rerun requires access under the applicable institutional data governance arrangements. Generated artifacts can contain row identifiers, clinical text, and costs. Store the input and output directories on approved infrastructure outside the code checkout.

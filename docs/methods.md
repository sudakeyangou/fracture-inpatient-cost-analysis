# Analysis methods

This document describes the implemented study pipeline. The public entry point reproduces the study using the original exports in a separate local run directory.

## Cohort, period, and outcome

- Unit of analysis is the hospitalization. Assign years by discharge date. Use the full year for 2020–2024 and January–October for 2025. Estimates use the observed admissions in those periods.
- Include qualifying fractures in adults aged 50 years or older. Scope A includes thoracolumbar and hip fractures. Scope B includes all of A plus distal radius, proximal humerus, and pelvis/sacrum fractures. Cervical spine fractures are outside both scopes. Femoral neck fractures remain eligible as hip fractures.
- Apply combinations of diagnosis text, diagnosis codes, and procedure information. The executable rules distinguish eligible recorded fractures from old fractures and healing problems, revision and aftercare, periprosthetic or tumor-related fractures, major associated injuries, and unresolved diagnosis, timing, or site conflicts. A blank procedure field indicates missing documentation. The site-based definition applies regardless of whether the record mentions osteoporosis or a low-energy mechanism.
- The outcome is the encounter's final total cost in nominal CNY, including costs borne by all payment sources. The full-year and partial-year comparisons are per-admission estimates, with no imputation for November–December 2025.

## Overall analysis

Fit one Gamma generalized linear model with a log link for each scope, with categorical year, age, sex, fracture site, and the year-by-site interaction. Age is modeled using a restricted cubic spline with knots at 60, 75, and 90 years. The primary model preserves changes in how patients were treated across years by leaving procedure and length of stay out of its adjustment set.

For each model, pool the included admissions across all six years to obtain the reference case mix. Set the year to each of the six values in turn, predict costs for all reference admissions, and average those predictions on the yuan scale. Use HC0 robust covariance and the delta method for pointwise 95% intervals. Use a log scale for mean and ratio intervals and the yuan scale for absolute differences. Compare 2025 with 2020 and apply Holm adjustment to the two overall endpoint p-values. The cohorts overlap.

## Within-procedure analysis

Compare admissions within the same fracture site and a clearly documented procedure group. The endpoint comparison requires at least 10 admissions in both 2020 and 2025, yielding nine groups for the study. Fit Gamma-log models with categorical year, age, sex, and supported diagnosis-based anatomical subtype categories. Pool subtypes with fewer than 10 admissions into an “other rare subtypes” category when assigning model levels. A group with a single available level requires no subtype coefficient. Standardize to the case mix of the pooled group and use Benjamini–Hochberg adjustment across the nine endpoint p-values.

The hip open reduction and intramedullary nail group has an anatomy category with a single admission. Its primary model uses all admissions in that procedure group and adjusts for age and sex. An additional check restricts the group to subtypes with more than one admission and includes subtype in the model.

## Sensitivity analyses and verification

- Refit the overall models with OLS on the original cost scale and HC3 robust covariance.
- Add diagnosis-based subtype nested within fracture site to the Gamma-log models.
- Repeat after excluding admissions with text suggesting higher-energy injury.
- Repeat for admissions with an osteoporosis diagnosis or a documented low-energy mechanism, where each site-year cell in the scope has at least five admissions. Scope A supports this comparison. The expanded scope does not meet the cell-size requirement and has coverage summaries without an adjusted subgroup estimate.
- Add six indicators of documented chronic diseases and a marker for an empty secondary diagnosis list. These indicators describe the discharge record.

The verification scripts reconstruct cohort summaries, model matrices, robust covariance, predictions, confidence intervals, and multiplicity adjustments. The primary Gamma coefficients are also checked against a separate score-equation solver. Each sensitivity model uses its own pooled reference case mix. The observational estimates describe differences across years and may reflect incomplete 2025 coverage, unmeasured severity, changes in clinical documentation, and correlation between repeat admissions. Reliable longitudinal linkage was unavailable.

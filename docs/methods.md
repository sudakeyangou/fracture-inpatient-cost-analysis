# Analysis methods

This document describes the implemented study pipeline. The public entry point reproduces the study using the original exports in a separate local run directory.

## Cohort, period, and outcome

- Unit of analysis is the hospitalization. Assign years by discharge date. The original annual and within-procedure analyses use the full year for 2020–2024 and January–October for 2025.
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

The verification scripts reconstruct cohort summaries, model matrices, robust covariance, predictions, confidence intervals, and multiplicity adjustments. The primary Gamma coefficients are also checked against a separate score-equation solver. Each original sensitivity model uses its own pooled reference case mix. The observational estimates describe differences across years and may reflect seasonal differences, unmeasured severity, changes in clinical documentation, and correlation between repeat admissions. Reliable longitudinal linkage was unavailable.

## Matched months and 2020 prices

The revision compares the original nominal estimates with two analyses restricted to January–October discharges in **every** study year (Table R4). Both matched-month fits reuse the original covariates and the same pooled reference case mix as the original overall model for that scope. The date restriction applies to model fitting. The reference for standardization contains every admission used in the original overall analysis of the scope. The revised abstract uses the nominal matched-month contrast for scope A.

The constant-price analysis divides each nominal admission cost by the chained January–October national all-items consumer price index for its year, rebased to 1 in 2020. Fit the same Gamma-log model to those costs. Report 2020-price yuan and HC0/delta-method pointwise intervals for the percentage reduction. The index measures general consumer inflation.

The input changes in percent compare January–October with the same period in the prior year. Source values come from the October releases of China's National Bureau of Statistics.

| Year | All-items CPI change (%) | Release |
| --- | ---: | --- |
| 2021 | 0.7 | [National Bureau of Statistics, October 2021](https://www.stats.gov.cn/sj/zxfb/202302/t20230203_1901272.html) |
| 2022 | 2.0 | [National Bureau of Statistics, October 2022](https://www.stats.gov.cn/sj/zxfb/202302/t20230203_1901647.html) |
| 2023 | 0.4 | [National Bureau of Statistics, October 2023](https://www.stats.gov.cn/sj/zxfb/202311/t20231109_1944382.html) |
| 2024 | 0.3 | [National Bureau of Statistics, October 2024](https://www.stats.gov.cn/xxgk/sjfb/zxfb2020/202411/t20241109_1957353.html) |
| 2025 | −0.1 | [National Bureau of Statistics, October 2025](https://www.stats.gov.cn/sj/zxfbhjd/202511/t20251109_1961826.html) |

## Reporting and independent checks for the revision

Table R5 reports yearly documentation counts among all included scope A admissions. It counts each diagnosis or procedure field group as present if it contains at least one entry, and counts procedure classifiability separately. Osteoporosis and low-energy descriptions can overlap. Table R6 gives the annual distribution of rule-based screening decisions among source admissions. The percentage with insufficient information uses all age-eligible source admissions in that year as the denominator.

The base R verification script recalculates the scope A documentation counts and independently refits the two Table S7 models highlighted in the revision. One adds six diagnosis-record indicators and the empty-secondary-diagnosis indicator. The other uses admissions with documented osteoporosis or low-energy injury. These checks use the exported discharge records. Independent physician review remains a planned exercise.

Figure 7 combines the annual nominal series for scope A, its three Table R4 contrasts, and seven procedure-group contrasts for the original periods. The seven groups are the scope A members of the original nine-procedure comparison family.

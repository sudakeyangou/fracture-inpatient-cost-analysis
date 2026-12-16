"""Reproduce the hospital analyses added for the manuscript revision."""

from collections import Counter
import csv
import json

import numpy as np
import statsmodels.api as sm

from fit_adjusted_costs import YEARS, Z
from paths import INTER, MODELS, RESULTS


SCREENING_STAGES = {
    "age_ineligible": "年龄不足",
    "outside_scope": "范围外",
    "other_protocol_exclusion": "排除",
    "insufficient": "信息不足",
    "included_B": "纳入比较",
}

# National all-items CPI, January–October versus the same months one year earlier.
# The national releases for each value are linked in docs/methods.md.
CPI_CHANGES_PCT = {2021: 0.7, 2022: 2.0, 2023: 0.4, 2024: 0.3, 2025: -0.1}


def cpi_factors():
    factors = {2020: 1.0}
    for year, change in CPI_CHANGES_PCT.items():
        factors[year] = factors[year - 1] * (1 + change / 100)
    return factors


def screening_tables(records):
    """Rebuild R5 and R6 from the saved screening decisions."""
    documentation, flow = [], []
    for year in YEARS:
        annual = [record for record in records if record["year"] == year]
        included_a = [record for record in annual if record["scope_a"]]
        statuses = Counter(record["status"] for record in annual)
        stages = {stage: statuses[label] for stage, label in SCREENING_STAGES.items()}
        eligible = sum(record["age"] is not None and record["age"] >= 50 for record in annual)
        if sum(stages.values()) != len(annual) or eligible != len(annual) - stages["age_ineligible"]:
            raise ValueError(f"Screening decisions or ages do not reconcile for {year}.")
        flow.append(
            dict(
                year=year,
                screened=len(annual),
                age_eligible=eligible,
                **stages,
                insufficient_pct_among_age_eligible=100 * stages["insufficient"] / eligible,
                included_A=len(included_a),
            )
        )
        osteoporosis = [record["osteo_diagnosis"] for record in included_a]
        low_energy = [record["mechanism"] == "有低能量文字证据" for record in included_a]
        documentation.append(
            dict(
                year=year,
                scopeA_n=len(included_a),
                principal_text_present=sum(
                    bool(record["main_diagnosis"].strip()) for record in included_a
                ),
                secondary_any=sum(bool(record["other_diagnoses"]) for record in included_a),
                procedure_any=sum(bool(record["procedures"]) for record in included_a),
                procedure_classifiable=sum(record["procedure_comparable"] for record in included_a),
                insufficient_full_screen_n=stages["insufficient"],
                osteoporosis_documented=sum(osteoporosis),
                low_energy_documented=sum(low_energy),
                either_documented=sum(o or e for o, e in zip(osteoporosis, low_energy, strict=True)),
            )
        )
    if sum(row["screened"] for row in flow) != len(records):
        raise ValueError("Some screening decisions are outside the reporting years.")
    return documentation, flow


def gamma_contrast(design, outcome, reference, years, keep, scope, scenario):
    """Refit one scenario and use the original pooled reference case mix."""
    fit_design = design[keep]
    fit_outcome = outcome[keep]
    if np.linalg.matrix_rank(fit_design) != design.shape[1]:
        raise ValueError(f"Rank-deficient design for {scope}, {scenario}.")
    result = sm.GLM(
        fit_outcome, fit_design, family=sm.families.Gamma(link=sm.families.links.Log())
    ).fit(maxiter=200, tol=1e-11, cov_type="HC0")
    if not result.converged:
        raise RuntimeError(f"Gamma model did not converge for {scope}, {scenario}.")

    # Outcomes are scaled to 10,000 yuan for fitting. Report the means in yuan.
    predicted = 10_000 * np.exp(reference @ result.params)
    means = predicted.mean(axis=1)
    gradients = np.einsum("yn,ynk->yk", predicted, reference) / reference.shape[1]
    log_ratio = np.log(means[-1] / means[0])
    gradient = gradients[-1] / means[-1] - gradients[0] / means[0]
    se = np.sqrt(gradient @ result.cov_params() @ gradient)
    ratio_low, ratio_high = np.exp([log_ratio - Z * se, log_ratio + Z * se])
    return dict(
        scope=scope,
        scenario=scenario,
        fit_n=int(keep.sum()),
        reference_n=reference.shape[1],
        n2020=int((keep & (years == YEARS[0])).sum()),
        n2025=int((keep & (years == YEARS[-1])).sum()),
        cny2020=float(means[0]),
        cny2025=float(means[-1]),
        reduction_pct=100 * (1 - np.exp(log_ratio)),
        reduction_lo=100 * (1 - ratio_high),
        reduction_hi=100 * (1 - ratio_low),
    )


def compare_expenditure(design, outcome, reference, years, months, scope):
    full_period = (months >= 1) & (months <= 12)
    if not full_period.all() or np.any(months[years == YEARS[-1]] > 10):
        raise ValueError("Discharge months exceed the study periods.")
    matched_months = months <= 10
    price = cpi_factors()
    deflators = np.array([price[year] for year in years])
    return [
        gamma_contrast(design, outcome, reference, years, full_period, scope, "submitted_nominal"),
        gamma_contrast(design, outcome, reference, years, matched_months, scope, "JanOct_nominal"),
        gamma_contrast(
            design,
            outcome / deflators,
            reference,
            years,
            matched_months,
            scope,
            "JanOct_2020prices_all_items_CPI",
        ),
    ]


def calculate_cost_sensitivity(records, models):
    checks = []
    for model in models:
        scope = model["scope"]
        by_id = {
            record["record_id"]: record
            for record in records
            if record["scope_b"] and (scope == "B" or record["scope_a"])
        }
        ids = model["record_ids"]
        if len(ids) != len(by_id) or set(ids) != by_id.keys():
            raise ValueError(f"Scope {scope} differs from the fitted overall model.")
        years = np.array([by_id[record_id]["year"] for record_id in ids])
        months = np.array([by_id[record_id]["month"] for record_id in ids])
        costs = np.array([by_id[record_id]["cost"] for record_id in ids])
        with np.load(MODELS / f"{model['model_id']}.npz") as saved:
            np.testing.assert_array_equal(years, saved["years"])
            np.testing.assert_allclose(costs, saved["y"] * 10_000, atol=0.011, rtol=0)
            estimates = compare_expenditure(
                saved["X"], saved["y"], saved["refX"], years, months, scope
            )
        original, matched, constant = estimates
        endpoint = model["endpoint"]
        np.testing.assert_allclose(
            [original["cny2020"], original["cny2025"]],
            [endpoint["baseline_adjusted_mean"], endpoint["adjusted_mean"]],
            atol=0.02,
            rtol=0,
        )
        np.testing.assert_allclose(
            [original["reduction_pct"], original["reduction_lo"], original["reduction_hi"]],
            [100 * (1 - endpoint[key]) for key in ("ratio_vs_2020", "ratio_ci_high", "ratio_ci_low")],
            atol=0.0001,
            rtol=0,
        )
        index = cpi_factors()[YEARS[-1]]
        np.testing.assert_allclose(
            [constant["cny2020"], constant["cny2025"]],
            [matched["cny2020"], matched["cny2025"] / index],
            atol=0.02,
            rtol=0,
        )
        delta_fields = ("reduction_pct", "reduction_lo", "reduction_hi")
        np.testing.assert_allclose(
            [constant[key] for key in delta_fields],
            [100 - (100 - matched[key]) / index for key in delta_fields],
            atol=0.0001,
            rtol=0,
        )
        checks.extend(estimates)
    return checks


def main():
    with (INTER / "two_scope_records.jsonl").open(encoding="utf-8") as source:
        records = [json.loads(line) for line in source]
    payload = json.loads((INTER / "adjusted_cost_payload.json").read_text(encoding="utf-8"))
    models = [model for model in payload["main_models"] if model["kind"] == "overall"]
    if [model["scope"] for model in models] != ["A", "B"]:
        raise ValueError("Expected one original overall cost model per scope.")

    documentation, flow = screening_tables(records)
    results = {
        "hospital_expenditure_sensitivity.csv": calculate_cost_sensitivity(records, models),
        "hospital_documentation_by_year.csv": documentation,
        "hospital_flow_by_year.csv": flow,
        "price_index_Jan_Oct.csv": [
            dict(year=year, index_2020_100=factor * 100) for year, factor in cpi_factors().items()
        ],
    }
    output = RESULTS / "revision"
    output.mkdir(parents=True, exist_ok=True)
    for name, rows in results.items():
        with (output / name).open("w", encoding="utf-8-sig", newline="") as destination:
            writer = csv.DictWriter(destination, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
    print("Reproduced the matched-month comparisons, CPI sensitivity, and annual audit tables.")


if __name__ == "__main__":
    main()

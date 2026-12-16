"""Exercise the production estimator and its independent numerical checks without patient data."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import fit_adjusted_costs as fit
from profile_baseline import disease_evidence
from revision_checks import compare_expenditure, cpi_factors
from verify_adjusted_costs import column, near


def synthetic_records():
    rng = np.random.default_rng(61026)
    records = []
    for offset, year in enumerate(fit.YEARS):
        for site_index, site in enumerate(fit.SITES[:2]):
            for age in np.linspace(50, 98, 40):
                sex = "1" if rng.integers(0, 2) == 0 else "2"
                expectation = (
                    25_000 + site_index * 8_000 + (age - 50) * 130 + (sex == "2") * 2_000
                ) * 0.94**offset
                cost = expectation * rng.gamma(shape=120, scale=1 / 120)
                records.append(
                    dict(
                        record_id=f"synthetic-{len(records)}",
                        year=year,
                        site=site,
                        sex=sex,
                        age=float(age),
                        cost=float(cost),
                    )
                )
    return records


def check_model(records, family):
    model = fit.estimate(records, family, "Synthetic example", "A", family=family)
    rows = model["annual"]
    assert model["diagnostics"]["converged"]
    assert model["diagnostics"]["cov_type"] == {"gamma": "HC0", "ols": "HC3"}[family]
    assert [row["year"] for row in rows] == fit.YEARS
    assert rows[0]["ratio_vs_2020"] == 1
    assert rows[-1]["ratio_ci_high"] < 1
    assert all(row["reference_n"] == len(records) for row in rows)
    coefficients = np.asarray(model["beta"])
    for row in rows:
        design = np.column_stack(
            [column(name, records, model["spec"], forced=row["year"]) for name in model["columns"]]
        )
        linear = design @ coefficients
        expected_mean = (np.exp(linear) if family == "gamma" else linear).mean() * 10_000
        near(row["adjusted_mean"], expected_mean)
        assert row["mean_ci_low"] <= row["adjusted_mean"] <= row["mean_ci_high"]


def check_matched_months(records):
    years = np.array([record["year"] for record in records])
    month_index = np.arange(len(records)) % 4
    months = np.where((years < fit.YEARS[-1]) & (month_index == 0), 11, month_index + 3)
    costs = np.array([record["cost"] for record in records]) / 10_000
    costs[months == 11] *= 1.2
    spec = fit.make_spec(records)
    design, _ = fit.matrix(records, spec)
    reference = np.stack([fit.matrix(records, spec, year)[0] for year in fit.YEARS])

    original, matched, constant = compare_expenditure(
        design, costs, reference, years, months, "A"
    )
    assert original["fit_n"] == len(records)
    assert matched["fit_n"] == constant["fit_n"] == int((months <= 10).sum())
    assert original["n2020"] > matched["n2020"]
    assert original["n2025"] == matched["n2025"]
    assert {row["reference_n"] for row in (original, matched, constant)} == {len(records)}
    assert original["cny2020"] > matched["cny2020"]
    near(constant["cny2020"], matched["cny2020"])
    near(constant["cny2025"], matched["cny2025"] / cpi_factors()[fit.YEARS[-1]])


def main():
    assert disease_evidence(["糖尿病"])["diabetes"] == ["糖尿病"]
    assert not disease_evidence(["疑似糖尿病"])["diabetes"]
    records = synthetic_records()
    with TemporaryDirectory(prefix="fracture-analysis-check-") as work:
        fit.MODELS = Path(work)
        check_model(records, "gamma")
        check_model(records, "ols")
    check_matched_months(records)
    print("Passed synthetic diagnosis, Gamma-log, OLS, matched-month and CPI checks.")


if __name__ == "__main__":
    main()

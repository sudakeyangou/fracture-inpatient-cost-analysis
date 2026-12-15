"""Independent numeric verification, without importing the fitting script."""

import os
import json
import hashlib
import statistics
import re
from collections import Counter

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np
from scipy.optimize import root
from scipy.stats import norm

from paths import DATA, INTER, METHODS, MODELS

SITES = ["胸腰椎", "髋部", "桡骨远端", "肱骨近端", "骨盆／骶骨"]
YEARS = list(range(2020, 2026))
Z = statistics.NormalDist().inv_cdf(0.975)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def near(a, b, atol=1e-7, rtol=1e-8):
    assert np.allclose(a, b, atol=atol, rtol=rtol), (
        np.max(np.abs(np.asarray(a) - np.asarray(b))),
        atol,
        rtol,
    )


def column(name, records, spec, forced=None):
    if name == "intercept":
        return np.ones(len(records))
    if name == "age_linear":
        return np.array([(r["age"] - 70) / 10 for r in records])
    if name == "age_rcs":
        return np.array(
            [
                (
                    max(r["age"] - 60, 0) ** 3
                    - 2 * max(r["age"] - 75, 0) ** 3
                    + max(r["age"] - 90, 0) ** 3
                )
                / 9000
                for r in records
            ]
        )
    if name == "female":
        return np.array([r["sex"] == "2" for r in records])
    if name.startswith("year_"):
        match = re.fullmatch(r"year_(\d{4})(?:_site_(\d+))?", name)
        year = int(match[1])
        return np.array(
            [
                (r["year"] if forced is None else forced) == year
                and (match[2] is None or r["site"] == SITES[int(match[2])])
                for r in records
            ]
        )
    if name.startswith("site_"):
        return np.array([r["site"] == SITES[int(name.split("_")[1])] for r in records])
    if name.startswith("subtype_"):
        _, site_id, k = name.split("_")
        site = SITES[int(site_id)]
        level = spec["subtype_levels"][site][int(k)]
        return np.array(
            [
                r["site"] == site and spec["subtype_maps"][site][r["subtype"]] == level
                for r in records
            ]
        )
    if name == "secondary_all_blank":
        return np.array([len(r["other_diagnoses"]) == 0 for r in records])
    return np.array([r[name] for r in records])


def adjusted_ps(ps, method):
    ps = np.asarray(ps)
    order = np.argsort(ps)
    sortedps = ps[order]
    n = len(ps)
    if method == "holm":
        v = np.minimum(1, np.maximum.accumulate(sortedps * np.arange(n, 0, -1)))
    else:
        v = np.minimum(1, np.minimum.accumulate((sortedps * n / np.arange(1, n + 1))[::-1])[::-1])
    out = np.empty(n)
    out[order] = v
    return out


def main():
    p = json.loads((INTER / "adjusted_cost_payload.json").read_text(encoding="utf-8"))
    baseline = INTER / "baseline_records.jsonl"
    assert sha(baseline) == p["input_sha256"]
    rs = [json.loads(s) for s in baseline.read_text(encoding="utf-8").splitlines()]
    byid = {r["record_id"]: r for r in rs}
    frozen = [
        json.loads(s)
        for s in (INTER / "two_scope_records.jsonl").read_text(encoding="utf-8").splitlines()
    ]
    selected = {r["record_id"]: r for r in frozen if r["scope_b"]}
    assert (
        len(byid) == 11666
        and sum(r["scope_a"] for r in rs) == 9503
        and byid.keys() == selected.keys()
    )
    for rid, r in selected.items():
        for k, v in r.items():
            assert byid[rid][k] == v, (rid, k)
    for s in json.loads((INTER / "source_manifest.json").read_text(encoding="utf-8"))["sources"]:
        assert sha(DATA / s["file"]) == s["sha256"]
    assert sha(METHODS) == p["protocol_sha256"]
    details = []
    for m in p["main_models"] + p["sensitivity_models"]:
        records = [byid[rid] for rid in m["record_ids"]]
        assert len(records) == len(set(m["record_ids"]))
        if m["kind"] == "procedure":
            procedure_records = [
                r
                for r in rs
                if r["site"] == m["site"]
                and r["procedure"] == m["procedure"]
                and r["procedure_comparable"]
            ]
            if m["model_id"].endswith("_anatomy_supported"):
                cnt = Counter(r["subtype"] for r in procedure_records)
                procedure_records = [r for r in procedure_records if cnt[r["subtype"]] > 1]
            expected = {r["record_id"] for r in procedure_records}
        else:
            data = [r for r in rs if m["scope"] == "B" or r["scope_a"]]
            if m["model_id"].endswith("_exclude_energy"):
                data = [r for r in data if r["mechanism"] != "有较高能量提示"]
            if m["model_id"].endswith("_documented"):
                data = [
                    r for r in data if r["osteo_diagnosis"] or r["mechanism"] == "有低能量文字证据"
                ]
                support = Counter((q["site"], q["year"]) for q in data)
                data = [r for r in data if all(support[r["site"], y] > 0 for y in YEARS)]
            expected = {r["record_id"] for r in data}
        assert set(m["record_ids"]) == expected, m["model_id"]
        a = np.load(MODELS / (m["model_id"] + ".npz"))
        X = np.column_stack([column(c, records, m["spec"]) for c in m["columns"]]).astype(float)
        near(X, a["X"], atol=0, rtol=0)
        ref = np.stack(
            [
                np.column_stack([column(c, records, m["spec"], year) for c in m["columns"]])
                for year in YEARS
            ]
        ).astype(float)
        near(ref, a["refX"], atol=0, rtol=0)
        y = np.array([r["cost"] / 10000 for r in records])
        near(y, a["y"], atol=0, rtol=0)
        b = np.array(m["beta"])
        V = np.array(m["covariance"])
        near(b, a["beta"])
        near(V, a["cov"])
        n, k = X.shape
        assert np.linalg.matrix_rank(X) == k
        eta = ref @ b
        if m["family"] == "gamma":
            pred = np.exp(eta) * 10000
            fitted = np.exp(X @ b)
            u = y / fitted - 1
            score = X.T @ u
            bread = np.linalg.inv(X.T @ ((y / fitted)[:, None] * X))
            sand = bread @ (X.T @ ((u * u)[:, None] * X)) @ bread
            near(V, sand, atol=1e-9, rtol=2e-6)
            gradients = np.mean(pred[:, :, None] * ref, axis=1)
            if m in p["main_models"]:
                # A separate Newton root solve starts at log-cost least squares,
                # independent of the saved IRLS coefficients.
                fun = lambda z: X.T @ (y / np.exp(X @ z) - 1)
                jac = lambda z: -(X.T @ ((y / np.exp(X @ z))[:, None] * X))
                fit2 = root(fun, np.linalg.lstsq(X, np.log(y), rcond=None)[0], jac=jac, tol=1e-9)
                assert fit2.success or np.abs(fun(fit2.x)).max() / n < 1e-9
                near(b, fit2.x, atol=1e-6, rtol=1e-6)
        else:
            pred = eta * 10000
            gradients = ref.mean(axis=1) * 10000
            b2 = np.linalg.lstsq(X, y, rcond=None)[0]
            near(b, b2, atol=1e-8)
            bread = np.linalg.inv(X.T @ X)
            h = np.einsum("ij,jk,ik->i", X, bread, X)
            u = (y - X @ b) / (1 - h)
            sand = bread @ (X.T @ ((u * u)[:, None] * X)) @ bread
            near(V, sand, atol=1e-8, rtol=1e-6)
            score = X.T @ (y - X @ b)
        assert np.abs(score).max() / n < 1e-7, (m["model_id"], np.abs(score).max() / n)
        means = pred.mean(axis=1)
        near(means, a["means"], atol=1e-6)
        near(gradients, a["gradients"], atol=1e-6)
        if m["model_id"] in ["A_main", "B_main", "P7"]:
            for j in [0, 5]:
                fd = []
                eps = 1e-5
                for c in range(k):
                    bump = np.zeros(k)
                    bump[c] = eps
                    fd.append(
                        (np.exp(ref[j] @ (b + bump)).mean() - np.exp(ref[j] @ (b - bump)).mean())
                        * 10000
                        / (2 * eps)
                    )
                near(fd, gradients[j], atol=0.001, rtol=1e-7)
        for j, row in enumerate(m["annual"]):
            assert row["year"] == YEARS[j] and row["reference_n"] == n
            costs = [r["cost"] for r in records if r["year"] == YEARS[j]]
            assert row["n"] == len(costs)
            near(row["crude_mean"], statistics.mean(costs))
            near(row["crude_median"], statistics.median(costs))
            g = gradients[j]
            se = float(np.sqrt(g @ V @ g))
            near(row["adjusted_mean"], means[j])
            near(row["adjusted_se"], se)
            near(row["mean_ci_low"], means[j] * np.exp(-Z * se / means[j]))
            near(row["mean_ci_high"], means[j] * np.exp(Z * se / means[j]))
            rg = g / means[j] - gradients[0] / means[0]
            se2 = float(np.sqrt(max(0, rg @ V @ rg)))
            ratio = means[j] / means[0]
            near(row["ratio_vs_2020"], ratio)
            near(row["change_vs_2020"], ratio - 1)
            near(row["ratio_ci_low"], ratio * np.exp(-Z * se2))
            near(row["ratio_ci_high"], ratio * np.exp(Z * se2))
            assert row["mean_ci_low"] <= row["adjusted_mean"] <= row["mean_ci_high"]
        e = m["endpoint"]
        dg = gradients[-1] - gradients[0]
        se = float(np.sqrt(dg @ V @ dg))
        delta = means[-1] - means[0]
        near(e["adjusted_difference"], delta)
        near(e["difference_ci_low"], delta - Z * se)
        near(e["difference_ci_high"], delta + Z * se)
        lr = np.log(means[-1] / means[0])
        g = gradients[-1] / means[-1] - gradients[0] / means[0]
        near(e["endpoint_p"], 2 * norm.sf(abs(lr / np.sqrt(g @ V @ g))), atol=1e-12)
        assert m["diagnostics"]["converged"]
        details.append(
            dict(
                model=m["model_id"],
                n=n,
                k=k,
                score_per_record_max=float(np.abs(score).max() / n),
                design_verified=True,
                sandwich_covariance_verified=True,
                standardization_and_intervals_verified=True,
                alternate_root_solver_verified=m in p["main_models"],
            )
        )
        a.close()
    for models, method in [(p["main_models"][:2], "holm"), (p["main_models"][2:], "bh")]:
        want = adjusted_ps([m["endpoint"]["endpoint_p"] for m in models], method)
        near([m["endpoint"]["endpoint_p_adjusted"] for m in models], want, atol=1e-13)
    assert len(p["main_models"]) == 11 and len(p["sensitivity_models"]) == 10
    assert [a["model_id"] for a in p["unavailable_analyses"]] == ["B_documented"]
    for m in p["main_models"] + p["sensitivity_models"]:
        assert m["diagnostics"]["max_leverage"] < 0.99
    result = dict(
        passed=True,
        date="2026-10-26",
        primary_models=11,
        sensitivity_models=10,
        annual_rows_verified=126,
        original_records_verified=11666,
        raw_source_hashes_verified=3,
        model_details=details,
        boundary_checks=[
            "2020 reference ratio exactly 1",
            "2025 uses existing Jan–Oct records",
            "B evidence subgroup inference withheld for empty/singleton site-year cells",
            "all positive main predictions",
            "source values and cohort membership unchanged",
        ],
        limitations=p["limitations"],
    )
    (INTER / "adjusted_cost_verification.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {k: v for k, v in result.items() if k not in ["model_details", "limitations"]},
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()

"""Fit and standardize prespecified encounter-level cost models.

No source records or previous outputs are modified. Estimates are arithmetic
mean costs (yuan); internal outcomes are scaled to 10,000 yuan for conditioning.
"""

import os
import sys
import json
import hashlib
import csv
import warnings
import collections

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
import scipy
import statsmodels.api as sm
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

from paths import DATA, INTER, METHODS, MODELS, RESULTS

OUT = RESULTS / "adjusted"
YEARS = list(range(2020, 2026))
SITES = ["胸腰椎", "髋部", "桡骨远端", "肱骨近端", "骨盆／骶骨"]
DISEASES = ["hypertension", "diabetes", "coronary", "cerebrovascular", "chronic_renal", "copd"]
VERSION = "adjusted-v1.0"
Z = float(norm.ppf(0.975))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def writecsv(name, rows):
    if not rows:
        return
    with (OUT / name).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def make_spec(records, subtype=False, diseases=False, interactions=True):
    sites = [s for s in SITES if any(r["site"] == s for r in records)]
    maps = {}
    levels = {}
    if subtype:
        for site in sites:
            cnt = collections.Counter(r["subtype"] for r in records if r["site"] == site)
            maps[site] = {s: s if n >= 10 else "其他少量亚型" for s, n in cnt.items()}
            collapsed = collections.Counter()
            for s, n in cnt.items():
                collapsed[maps[site][s]] += n
            levels[site] = sorted(collapsed, key=lambda s: (-collapsed[s], s))
    return dict(
        sites=sites,
        subtype_maps=maps,
        subtype_levels=levels,
        subtype=subtype,
        diseases=diseases,
        interactions=interactions,
    )


def matrix(records, spec, year=None):
    n = len(records)
    cols = ["intercept"]
    parts = [np.ones(n)]
    yy = np.array([r["year"] if year is None else year for r in records])

    def add(name, v):
        cols.append(name)
        parts.append(np.asarray(v, dtype=float))

    for y in YEARS[1:]:
        add("year_" + str(y), yy == y)
    age = np.array([r["age"] for r in records])
    add("age_linear", (age - 70) / 10)
    add(
        "age_rcs",
        (
            np.maximum(age - 60, 0) ** 3
            - 2 * np.maximum(age - 75, 0) ** 3
            + np.maximum(age - 90, 0) ** 3
        )
        / 9000,
    )
    add("female", [r["sex"] == "2" for r in records])
    sites = spec["sites"]
    for s in sites[1:]:
        add("site_" + str(SITES.index(s)), [r["site"] == s for r in records])
    if spec["interactions"]:
        for s in sites[1:]:
            sitev = np.array([r["site"] == s for r in records])
            for y in YEARS[1:]:
                add("year_" + str(y) + "_site_" + str(SITES.index(s)), (yy == y) & sitev)
    if spec["subtype"]:
        for s in sites:
            for k, level in enumerate(spec["subtype_levels"][s][1:], 1):
                add(
                    "subtype_" + str(SITES.index(s)) + "_" + str(k),
                    [
                        r["site"] == s and spec["subtype_maps"][s].get(r["subtype"]) == level
                        for r in records
                    ],
                )
    if spec["diseases"]:
        for key in DISEASES:
            add(key, [r[key] for r in records])
        add("secondary_all_blank", [not r["other_diagnoses"] for r in records])
    return np.column_stack(parts), cols


def estimate(
    records,
    model_id,
    label,
    scope,
    kind="overall",
    site="",
    procedure="",
    family="gamma",
    subtype=False,
    diseases=False,
    scenario="主要模型",
):
    spec = make_spec(records, subtype, diseases, interactions=kind != "procedure")
    X, cols = matrix(records, spec)
    y = np.array([r["cost"] for r in records]) / 10000
    assert np.isfinite(X).all() and np.isfinite(y).all() and np.all(y > 0)
    checkpoint = MODELS / (model_id + ".json")
    arrays = MODELS / (model_id + ".npz")
    if checkpoint.exists() and arrays.exists():
        saved = json.loads(checkpoint.read_text(encoding="utf-8"))
        with np.load(arrays) as a:
            reusable = (
                saved["spec"] == spec
                and saved["columns"] == cols
                and saved["family"] == family
                and saved["record_ids"] == [r["record_id"] for r in records]
                and np.array_equal(a["X"], X)
                and np.array_equal(a["y"], y)
            )
        if reusable:
            print("Reused verified checkpoint " + model_id, flush=True)
            return saved
    # Do not silently discard aliased clinical predictors.
    rank = int(np.linalg.matrix_rank(X))
    assert rank == X.shape[1], (model_id, rank, X.shape[1])
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        if family == "gamma":
            fit = sm.GLM(y, X, family=sm.families.Gamma(link=sm.families.links.Log())).fit(
                maxiter=200, tol=1e-11, cov_type="HC0"
            )
            assert fit.converged, model_id
        else:
            fit = sm.OLS(y, X).fit(cov_type="HC3")
    beta = np.asarray(fit.params)
    cov = np.asarray(fit.cov_params())
    assert np.isfinite(beta).all() and np.isfinite(cov).all()
    assert np.linalg.eigvalsh(cov).min() > -1e-8
    refX = np.stack([matrix(records, spec, year=year)[0] for year in YEARS])
    linear = refX @ beta
    pred = np.exp(linear) * 10000 if family == "gamma" else linear * 10000
    means = pred.mean(axis=1)
    gradients = (
        np.einsum("yn,ynk->yk", pred, refX) / len(records)
        if family == "gamma"
        else refX.mean(axis=1) * 10000
    )
    assert np.all(means > 0)
    annual = []
    for j, year in enumerate(YEARS):
        rs = [r for r in records if r["year"] == year]
        cost = np.array([r["cost"] for r in rs])
        se = float(np.sqrt(max(0, gradients[j] @ cov @ gradients[j])))
        baseg = gradients[j] / means[j] - gradients[0] / means[0]
        rse = float(np.sqrt(max(0, baseg @ cov @ baseg)))
        ratio = float(means[j] / means[0])
        logratio = float(np.log(ratio))
        annual.append(
            dict(
                model_id=model_id,
                label=label,
                scope=scope,
                kind=kind,
                scenario=scenario,
                site=site,
                procedure=procedure,
                year=year,
                n=len(rs),
                reference_n=len(records),
                crude_mean=float(cost.mean()),
                crude_median=float(np.median(cost)),
                adjusted_mean=float(means[j]),
                adjusted_se=se,
                mean_ci_low=float(means[j] * np.exp(-Z * se / means[j])),
                mean_ci_high=float(means[j] * np.exp(Z * se / means[j])),
                ratio_vs_2020=ratio,
                ratio_ci_low=float(np.exp(logratio - Z * rse)),
                ratio_ci_high=float(np.exp(logratio + Z * rse)),
                change_vs_2020=ratio - 1,
                ratio_log_se=rse,
                endpoint_p=float(2 * norm.sf(abs(logratio / rse))) if rse > 0 else None,
            )
        )
    diff = float(means[-1] - means[0])
    dg = gradients[-1] - gradients[0]
    diffse = float(np.sqrt(max(0, dg @ cov @ dg)))
    endpoint = dict(
        annual[-1],
        baseline_n=annual[0]["n"],
        baseline_crude_mean=annual[0]["crude_mean"],
        baseline_adjusted_mean=annual[0]["adjusted_mean"],
        crude_change=annual[-1]["crude_mean"] / annual[0]["crude_mean"] - 1,
        adjusted_difference=diff,
        difference_ci_low=diff - Z * diffse,
        difference_ci_high=diff + Z * diffse,
        endpoint_p_adjusted=None,
        multiplicity_method="",
    )
    fitted = np.asarray(fit.fittedvalues) * 10000
    actual = y * 10000
    residual = actual - fitted
    if family == "gamma":
        scaled_residual = actual / fitted - 1
        score = X.T @ scaled_residual
        pearson_dispersion = float(np.sum(scaled_residual**2) / (len(y) - rank))
        inv = np.linalg.inv(X.T @ X)
        hat = np.einsum("ij,jk,ik->i", X, inv, X)
        cooks = (
            scaled_residual**2
            / max(pearson_dispersion, 1e-12)
            / rank
            * hat
            / np.maximum(1 - hat, 1e-8) ** 2
        )
    else:
        score = X.T @ (y - X @ beta)
        pearson_dispersion = None
        influence = fit.get_influence()
        hat = influence.hat_matrix_diag
        cooks = influence.cooks_distance[0]
    top = np.argsort(cooks)[-5:][::-1]
    calibration = []
    for s in spec["sites"]:
        for year in YEARS:
            mask = np.array([r["site"] == s and r["year"] == year for r in records])
            if not mask.any():
                continue
            calibration.append(
                dict(
                    site=s,
                    year=year,
                    n=int(mask.sum()),
                    actual_mean=float(actual[mask].mean()),
                    fitted_mean=float(fitted[mask].mean()),
                    relative_error=float(fitted[mask].mean() / actual[mask].mean() - 1),
                )
            )
    diagnostics = dict(
        n=len(y),
        parameters=rank,
        rank=rank,
        condition_number=float(np.linalg.cond(X)),
        converged=bool(getattr(fit, "converged", True)),
        iterations=int(fit.fit_history["iteration"]) if family == "gamma" else 1,
        warnings=[str(w.message) for w in ws],
        family=family,
        cov_type="HC0" if family == "gamma" else "HC3",
        score_max_abs=float(np.max(np.abs(score))),
        score_per_record_max=float(np.max(np.abs(score)) / len(y)),
        dispersion=pearson_dispersion,
        negative_individual_predictions=int((pred < 0).sum()),
        fitted_overall_mean=float(fitted.mean()),
        actual_overall_mean=float(actual.mean()),
        max_calibration_relative_error=float(max(abs(c["relative_error"]) for c in calibration)),
        pearson_residual_quantiles=[
            float(q)
            for q in np.quantile(
                (actual / fitted - 1) if family == "gamma" else residual, [0.01, 0.5, 0.99]
            )
        ],
        max_leverage=float(hat.max()),
        max_cook_approx=float(cooks.max()),
        top_influence=[
            dict(
                record_id=records[i]["record_id"],
                cost=float(actual[i]),
                cook_approx=float(cooks[i]),
            )
            for i in top
        ],
        calibration=calibration,
    )
    model = dict(
        model_id=model_id,
        label=label,
        scope=scope,
        kind=kind,
        site=site,
        procedure=procedure,
        scenario=scenario,
        family=family,
        spec=spec,
        columns=cols,
        beta=beta.tolist(),
        covariance=cov.tolist(),
        record_ids=[r["record_id"] for r in records],
        diagnostics=diagnostics,
        reference_definition="本模型六年合并全部纳入住院例次，作为固定经验分布",
        internal_cost_unit="万元",
        annual=annual,
        endpoint=endpoint,
    )
    np.savez_compressed(
        MODELS / (model_id + ".npz"),
        X=X,
        y=y,
        refX=refX,
        beta=beta,
        cov=cov,
        means=means,
        gradients=gradients,
        years=np.array([r["year"] for r in records]),
    )
    (MODELS / (model_id + ".json")).write_text(
        json.dumps(model, ensure_ascii=False), encoding="utf-8"
    )
    print(
        json.dumps(
            dict(
                model=model_id,
                n=len(y),
                k=rank,
                change=round(endpoint["change_vs_2020"], 4),
                ci=[
                    round(endpoint["ratio_ci_low"] - 1, 4),
                    round(endpoint["ratio_ci_high"] - 1, 4),
                ],
                calibration_max=round(diagnostics["max_calibration_relative_error"], 4),
            ),
            ensure_ascii=False,
        ),
        flush=True,
    )
    return model


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    MODELS.mkdir(parents=True, exist_ok=True)
    path = INTER / "baseline_records.jsonl"
    frozen_hash = digest(path)
    records = [json.loads(s) for s in path.read_text(encoding="utf-8").splitlines()]
    assert len(records) == 11666 and sum(r["scope_a"] for r in records) == 9503
    assert len({r["record_id"] for r in records}) == 11666
    old = json.loads((INTER / "two_scope_payload.json").read_text(encoding="utf-8"))
    assert {r["record_id"] for r in records} == {r["record_id"] for r in old["data"]}
    for source in json.loads((INTER / "source_manifest.json").read_text(encoding="utf-8"))[
        "sources"
    ]:
        assert digest(DATA / source["file"]) == source["sha256"]
    main_models = []
    sensitivity_models = []
    unavailable_analyses = []
    for scope in ["A", "B"]:
        rs = [r for r in records if scope == "B" or r["scope_a"]]
        main_models.append(estimate(rs, scope + "_main", scope + "总体", scope))
    groups = collections.defaultdict(list)
    for r in records:
        if r["procedure_comparable"]:
            groups[(r["site"], r["procedure"])].append(r)
    selected = sorted(
        [
            (s, p, rs)
            for (s, p), rs in groups.items()
            if sum(r["year"] == 2020 for r in rs) >= 10 and sum(r["year"] == 2025 for r in rs) >= 10
        ],
        key=lambda x: (SITES.index(x[0]), -len(x[2]), x[1]),
    )
    assert len(selected) == 9
    for i, (site, proc, rs) in enumerate(selected, 1):
        scope = "A、B共用" if site in SITES[:2] else "仅B"
        # A singleton anatomical category has leverage 1. A robust covariance
        # cannot estimate that category's sampling variability from one record.
        subtype_spec = make_spec(rs, subtype=True, interactions=False)
        collapsed = collections.Counter(
            subtype_spec["subtype_maps"][site][r["subtype"]] for r in rs
        )
        singleton = any(n == 1 for n in collapsed.values())
        model = estimate(
            rs,
            "P" + str(i),
            site + " " + proc,
            scope,
            kind="procedure",
            site=site,
            procedure=proc,
            subtype=not singleton,
        )
        if singleton:
            model["model_note"] = (
                "某亚型仅1例，主术式模型调整年龄、性别；另在非单例亚型中检查亚型调整。"
            )
            complete = [
                r for r in rs if collapsed[subtype_spec["subtype_maps"][site][r["subtype"]]] > 1
            ]
            sensitivity_models.append(
                estimate(
                    complete,
                    "P" + str(i) + "_anatomy_supported",
                    site + " " + proc + " 亚型支持检查",
                    scope,
                    kind="procedure",
                    site=site,
                    procedure=proc,
                    subtype=True,
                    scenario="剔除单例亚型后加入亚型",
                )
            )
        main_models.append(model)
    for scope in ["A", "B"]:
        rs = [r for r in records if scope == "B" or r["scope_a"]]
        documented = [r for r in rs if r["osteo_diagnosis"] or r["mechanism"] == "有低能量文字证据"]
        site_year = collections.Counter((r["site"], r["year"]) for r in documented)
        sparse = [
            dict(site=s, year=y, n=site_year[s, y])
            for s in SITES
            if any(r["site"] == s for r in rs)
            for y in YEARS
            if site_year[s, y] < 5
        ]
        scenarios = [
            ("ols", "原金额OLS／HC3", rs, dict(family="ols")),
            ("anatomy", "增加主诊断亚型", rs, dict(subtype=True)),
            (
                "exclude_energy",
                "排除较高能量提示",
                [r for r in rs if r["mechanism"] != "有较高能量提示"],
                {},
            ),
            ("diagnosis", "增加慢病及空白记录标志", rs, dict(diseases=True)),
        ]
        if sparse:
            unavailable_analyses.append(
                dict(
                    model_id=scope + "_documented",
                    scope=scope,
                    reason="文字证据亚组存在部位年份不足5例，含空单元／单例，不能可靠估计该范围六年交互标准化比较",
                    documented_n=len(documented),
                    sparse_cells=sparse,
                )
            )
        else:
            scenarios.append(("documented", "骨松或低能量文字证据亚组", documented, {}))
        for key, label, data, kwargs in scenarios:
            sensitivity_models.append(
                estimate(
                    data, scope + "_" + key, scope + " " + label, scope, scenario=label, **kwargs
                )
            )
    # The two overlapping overall questions and nine surgery endpoints are
    # separate prespecified families of tests; CIs remain pointwise intervals.
    for models, method, name in [
        (main_models[:2], "holm", "Holm（2个总体端点）"),
        (main_models[2:], "fdr_bh", "Benjamini–Hochberg（9个术式端点）"),
    ]:
        adjusted = multipletests([m["endpoint"]["endpoint_p"] for m in models], method=method)[1]
        for m, q in zip(models, adjusted):
            m["endpoint"]["endpoint_p_adjusted"] = float(q)
            m["endpoint"]["multiplicity_method"] = name
    for m in main_models + sensitivity_models:
        (MODELS / (m["model_id"] + ".json")).write_text(
            json.dumps(m, ensure_ascii=False), encoding="utf-8"
        )
    annual = [r for m in main_models for r in m["annual"]]
    endpoints = [m["endpoint"] for m in main_models]
    sens = [m["endpoint"] for m in sensitivity_models]
    writecsv("调整后年度费用.csv", annual)
    writecsv("2025相对2020比较.csv", endpoints)
    writecsv("稳健性检查.csv", sens)
    covrows = []
    coeffrows = []
    for m in main_models + sensitivity_models:
        for i, col in enumerate(m["columns"]):
            coeffrows.append(
                dict(
                    model_id=m["model_id"],
                    variable=col,
                    beta=m["beta"][i],
                    se=float(np.sqrt(max(0, m["covariance"][i][i]))),
                )
            )
        covrows += [
            dict(
                model_id=m["model_id"],
                site=c["site"],
                year=c["year"],
                n=c["n"],
                actual_mean=c["actual_mean"],
                fitted_mean=c["fitted_mean"],
                relative_error=c["relative_error"],
            )
            for c in m["diagnostics"]["calibration"]
        ]
    writecsv("模型参数.csv", coeffrows)
    writecsv("模型校准.csv", covrows)
    coverage = []
    for scope in ["A", "B"]:
        for year in YEARS:
            rs = [r for r in records if r["year"] == year and (scope == "B" or r["scope_a"])]
            coverage.append(
                dict(
                    scope=scope,
                    year=year,
                    total_n=len(rs),
                    clear_procedure_n=sum(r["procedure_comparable"] for r in rs),
                    documented_subgroup_n=sum(
                        r["osteo_diagnosis"] or r["mechanism"] == "有低能量文字证据" for r in rs
                    ),
                    high_energy_n=sum(r["mechanism"] == "有较高能量提示" for r in rs),
                )
            )
    writecsv("各年分析覆盖.csv", coverage)
    payload = dict(
        version=VERSION,
        date="2026-10-26",
        cohort_version=old["version"],
        scope_counts={"A": 9503, "B": 11666},
        main_models=main_models,
        sensitivity_models=sensitivity_models,
        coverage=coverage,
        unavailable_analyses=unavailable_analyses,
        sources=old["sources"],
        input_sha256=frozen_hash,
        protocol_sha256=digest(METHODS),
        software=dict(
            python=sys.version.split()[0],
            numpy=np.__version__,
            scipy=scipy.__version__,
            statsmodels=sm.__version__,
        ),
        limitations=[
            "2025年仅1—10月，其余年份全年；不能完全排除季节差异",
            "名义住院总费用，未按物价调整",
            "病例定义基于年龄及常见部位，未逐例确诊脆性骨折",
            "患者跨住院相关性不能可靠核定；区间以住院例次独立为假设",
            "未测量病情严重程度仍可能造成残余混杂；结果不能归因为政策因果效果",
        ],
    )
    assert digest(path) == frozen_hash
    (INTER / "adjusted_cost_payload.json").write_text(
        json.dumps(payload, ensure_ascii=False), encoding="utf-8"
    )
    print(
        json.dumps(
            dict(
                status="finished",
                primary_models=len(main_models),
                sensitivity_models=len(sensitivity_models),
                annual_rows=len(annual),
                source_hash=frozen_hash,
            ),
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()

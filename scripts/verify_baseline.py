"""Independent audit of the descriptive baseline tables for frozen cohorts.

Aggregate expectations are rebuilt from two_scope_records.jsonl with standard
library statistics. Production functions are used only for targeted text-rule
boundary tests, never to calculate aggregate expectations.
"""

from collections import Counter
import hashlib
import json
import math
import statistics
import unicodedata

from paths import INTER

REPORT = INTER / "baseline_verification.json"
YEARS = list(range(2020, 2026))
SITES = ["胸腰椎", "髋部", "桡骨远端", "肱骨近端", "骨盆／骶骨"]
SCOPES = ["A 胸腰椎＋髋部", "B 扩展常见部位"]
DISEASE_KEYS = ("hypertension", "diabetes", "coronary", "cerebrovascular", "chronic_renal", "copd")
CHECKS = Counter()


def check(condition, label):
    CHECKS[label] += 1
    if not condition:
        raise AssertionError(label)


def close(left, right, label):
    check(
        left is None
        if right is None
        else left is not None and math.isclose(left, right, rel_tol=1e-11, abs_tol=1e-11),
        label,
    )


def read_jsonl(path):
    with path.open(encoding="utf-8") as handle:
        return [json.loads(line) for line in handle if line.strip()]


def normalized(label):
    return "".join(unicodedata.normalize("NFKC", label).split())


def recorded_diseases(record):
    """Independent, data-reviewed dictionary; no production classifier import."""
    labels = [normalized(x) for x in [record["main_diagnosis"]] + record["other_diagnoses"]]
    labels = [
        x
        for x in labels
        if not any(
            word in x
            for word in ("疑似", "可疑", "待排", "待除外", "考虑", "可能", "家族史", "排除诊断")
        )
    ]
    coronary = (
        "冠心病",
        "冠状动脉粥样硬化",
        "冠状动脉性心脏病",
        "冠状动脉狭窄",
        "心肌梗死",
        "心绞痛",
        "冠状动脉供血不足",
        "急性冠脉综合征",
    )
    cerebral = ("脑梗死", "脑卒中", "脑出血", "短暂性脑缺血", "缺血性脑血管病", "脑血管病")
    renal = ("慢性肾脏病", "慢性肾病", "慢性肾功能不全", "慢性肾衰竭", "慢性肾炎")
    return {
        "hypertension": any(
            "高血压" in x and not any(t in x for t in ("围手术期", "肺动脉", "门脉"))
            for x in labels
        ),
        "diabetes": any("糖尿病" in x for x in labels),
        "coronary": any(
            "肌桥" not in x
            and (
                any(t in x for t in coronary) or ("冠状动脉" in x and ("支架" in x or "搭桥" in x))
            )
            for x in labels
        ),
        "cerebrovascular": any(
            any(t in x for t in cerebral) and "外伤" not in x and "创伤" not in x for x in labels
        ),
        "chronic_renal": any(any(t in x for t in renal) for x in labels),
        "copd": any("慢性阻塞性肺" in x for x in labels),
    }


def quantile(values, probability):
    ordered = sorted(values)
    rank = (len(ordered) - 1) * probability
    lo = math.floor(rank)
    hi = math.ceil(rank)
    return ordered[lo] + (ordered[hi] - ordered[lo]) * (rank - lo)


def numeric(values, kind):
    if kind == "mean":
        return statistics.mean(values)
    if kind == "sd":
        return statistics.stdev(values)
    if kind == "median":
        return statistics.median(values)
    return quantile(values, {"p25": 0.25, "p75": 0.75}[kind])


def summary_expectation(key, records):
    n = len(records)
    if key == "n":
        return n, n, n
    if key.startswith("age_") or key.startswith("los_"):
        field, stat = key.split("_", 1)
        vals = [r[field] for r in records if r[field] is not None]
        return None, len(vals), numeric(vals, stat)
    if key == "other_n":
        return None, n, statistics.mean(len(r["other_diagnoses"]) for r in records)
    tests = {
        "sex_男": lambda r: r["sex"] == "1",
        "sex_女": lambda r: r["sex"] == "2",
        "ageband_50—59岁": lambda r: 50 <= r["age"] < 60,
        "ageband_60—69岁": lambda r: 60 <= r["age"] < 70,
        "ageband_70—79岁": lambda r: 70 <= r["age"] < 80,
        "ageband_≥80岁": lambda r: r["age"] >= 80,
        "comparable": lambda r: r["procedure_comparable"],
        "blank": lambda r: not r["procedures"],
        "unclear": lambda r: bool(r["procedures"]) and not r["procedure_comparable"],
        "other_blank": lambda r: not r["other_diagnoses"],
        "other_full": lambda r: len(r["other_diagnoses"]) == 10,
        "osteoporosis": lambda r: r["osteo_diagnosis"],
    }
    if key.startswith("site_"):
        pred = lambda r: r["site"] == key.removeprefix("site_")
    elif key.startswith("mechanism_"):
        pred = lambda r: r["mechanism"] == key.removeprefix("mechanism_")
    elif key in DISEASE_KEYS:
        pred = lambda r: recorded_diseases(r)[key]
    else:
        check(key in tests, "all_summary_keys_understood")
        pred = tests[key]
    numerator = sum(bool(pred(r)) for r in records)
    return numerator, n, numerator / n if n else None


def boundary_tests():
    from profile_baseline import disease_evidence

    examples = [
        ("糖尿病不伴有并发症", "diabetes", True),
        ("血糖升高", "diabetes", False),
        ("可疑冠心病观察", "coronary", False),
        ("冠状动脉肌桥", "coronary", False),
        ("冠状动脉支架植入后状态", "coronary", True),
        ("围手术期高血压", "hypertension", False),
        ("原发性高血压", "hypertension", True),
        ("肾衰竭", "chronic_renal", False),
        ("急性肾功能不全", "chronic_renal", False),
        ("慢性肾功能不全", "chronic_renal", True),
        ("慢性阻塞性肺病", "copd", True),
        ("慢性支气管炎", "copd", False),
        ("肺气肿", "copd", False),
        ("脑梗死个人史", "cerebrovascular", True),
        ("外伤性脑出血", "cerebrovascular", False),
        ("疑似糖尿病", "diabetes", False),
    ]
    for label, key, expected in examples:
        check(bool(disease_evidence([label])[key]) == expected, "disease_boundary_cases")
    evidence = disease_evidence(["糖尿病", "糖尿病"])
    check(evidence["diabetes"] == ["糖尿病"], "disease_evidence_deduplicated")
    return len(examples)


def main():
    source_path = INTER / "two_scope_records.jsonl"
    source_digest = hashlib.sha256(source_path.read_bytes()).hexdigest()
    frozen_all = read_jsonl(source_path)
    source = [r for r in frozen_all if r["scope_b"]]
    result = read_jsonl(INTER / "baseline_records.jsonl")
    payload = json.loads((INTER / "baseline_payload.json").read_text(encoding="utf-8"))
    produced_summary = json.loads((INTER / "baseline_summary.json").read_text(encoding="utf-8"))
    by_id = {r["record_id"]: r for r in result}
    check(len(by_id) == len(result) == len(source) == 11666, "B_count_unique")
    check(sum(r["scope_a"] for r in source) == 9503, "A_count")
    check(set(by_id) == {r["record_id"] for r in source}, "frozen_ID_set_unchanged")
    for r in source:
        new = by_id[r["record_id"]]
        check(
            all(key in new and new[key] == value for key, value in r.items()),
            "all_existing_record_fields_unchanged_including_cost",
        )
        check(new["sex_label"] == {"1": "男", "2": "女"}[r["sex"]], "sex_label_user_confirmed")
        check(r["age"] is not None and r["age"] >= 50, "age_present_eligible")
        check(r["los"] is not None and r["los"] > 0, "LOS_present_positive")
        check(len(r["other_diagnoses"]) <= 10, "diagnosis_slots_at_most_ten")
        independent = recorded_diseases(r)
        check(
            all(new[key] == value for key, value in independent.items()),
            "disease_flags_independent",
        )
    check(payload["scope_counts"] == {"A": 9503, "B": 11666}, "payload_cohort_counts")
    check(payload["sex_mapping"] == {"1": "男", "2": "女"}, "payload_sex_mapping")
    check(produced_summary["source_hash"] == source_digest, "summary_frozen_input_hash")
    cell_by_id = {c["id"]: c for c in payload["cells"]}
    check(len(cell_by_id) == len(payload["cells"]), "statistical_cells_unique")
    series_by_id = {s["id"]: s for s in payload["summary_series"] + payload["detail_series"]}
    check(
        len(series_by_id) == len(payload["summary_series"]) + len(payload["detail_series"]),
        "statistical_series_unique",
    )
    references = [cid for s in series_by_id.values() for cid in s["cells"]]
    check(Counter(references) == Counter(cell_by_id.keys()), "all_cells_referenced_once")

    for scope in SCOPES:
        short = scope[0]
        annual = {
            year: [r for r in source if r["year"] == year and (short == "B" or r["scope_a"])]
            for year in YEARS
        }
        for series in [s for s in payload["summary_series"] if s["scope"] == scope]:
            key = series["id"].split("|", 2)[2]
            check(len(series["cells"]) == 6, "summary_six_years")
            for cid, year in zip(series["cells"], YEARS):
                cell = cell_by_id[cid]
                expected_num, expected_den, expected_value = summary_expectation(key, annual[year])
                check(
                    cell["year"] == year and cell["series_id"] == series["id"],
                    "cell_year_and_series",
                )
                check(cell["numerator"] == expected_num, "independent_summary_numerator")
                check(cell["denominator"] == expected_den, "independent_summary_denominator")
                close(cell["value"], expected_value, "independent_summary_value")
        for year in YEARS:
            for category in ["ageband_", "sex_", "site_", "mechanism_"]:
                relevant = [
                    s
                    for s in payload["summary_series"]
                    if s["scope"] == scope and s["id"].split("|", 2)[2].startswith(category)
                ]
                total = sum(cell_by_id[s["cells"][year - 2020]]["numerator"] for s in relevant)
                check(total == len(annual[year]), "mutually_exclusive_summary_categories_sum_to_n")
            operation = [
                s
                for s in payload["summary_series"]
                if s["scope"] == scope and s["section"] == "手术记录完整性"
            ]
            check(
                sum(cell_by_id[s["cells"][year - 2020]]["numerator"] for s in operation)
                == len(annual[year]),
                "procedure_completeness_categories_sum_to_n",
            )

    for site in SITES:
        for year in YEARS:
            site_records = [r for r in result if r["site"] == site and r["year"] == year]
            n = len(site_records)
            section_series = [s for s in payload["detail_series"] if s.get("site") == site]
            check(bool(section_series), "every_site_has_detail_series")
            for series in section_series:
                cell = cell_by_id[series["cells"][year - 2020]]
                check(cell["denominator"] == n, "site_detail_denominator")
                check(cell["year"] == year, "detail_year")
                key = series["id"].split("|", 2)[2]
                if key == "n":
                    expected = n
                elif key.startswith("subtype_"):
                    expected = sum(
                        r["subtype"] == key.removeprefix("subtype_") for r in site_records
                    )
                elif key.startswith("broad_"):
                    expected = sum(
                        r["broad_procedure"] == key.removeprefix("broad_") for r in site_records
                    )
                elif key == "coexisting":
                    expected = sum(r["coexisting_subtypes"] for r in site_records)
                elif key == "comparable":
                    expected = sum(r["procedure_comparable"] for r in site_records)
                elif key == "blank":
                    expected = sum(not r["procedures"] for r in site_records)
                elif key == "unspecified_fix":
                    expected = sum(
                        r["procedure"] == "内固定，器械／方式未明确" for r in site_records
                    )
                else:
                    raise AssertionError("Unrecognized detail statistic key")
                check(cell["numerator"] == expected, "detail_numerator_from_record_flags")
                close(
                    cell["value"],
                    expected if key == "n" else expected / n if n else None,
                    "detail_value_from_record_flags",
                )
            for category in ["subtype_", "broad_"]:
                matching = [
                    s for s in section_series if s["id"].split("|", 2)[2].startswith(category)
                ]
                check(
                    sum(cell_by_id[s["cells"][year - 2020]]["numerator"] for s in matching) == n,
                    "mutually_exclusive_site_categories_sum_to_n",
                )

    boundaries = boundary_tests()
    check(
        hashlib.sha256(source_path.read_bytes()).hexdigest() == source_digest,
        "frozen_input_unchanged_during_verification",
    )
    return {
        "passed": True,
        "generated_on": "2026-10-15",
        "source_sha256": source_digest,
        "checks": dict(CHECKS),
        "total_checks": sum(CHECKS.values()),
        "disease_boundary_cases": boundaries,
        "scope_counts": {"A": 9503, "B": 11666},
        "independent_statistics": "Annual cohort counts, demographics, age/LOS statistics, diagnosis documentation and six disease flags rebuilt from frozen records without production functions.",
        "scope_limit": "Subtype and procedure table cells are checked against record-level classifications.",
    }


if __name__ == "__main__":
    try:
        report = main()
    except Exception as exc:
        report = {
            "passed": False,
            "generated_on": "2026-10-15",
            "checks": dict(CHECKS),
            "total_checks": sum(CHECKS.values()),
            "error": str(exc),
            "error_type": type(exc).__name__,
        }
        REPORT.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        print(json.dumps(report, ensure_ascii=False))
        raise
    REPORT.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False))

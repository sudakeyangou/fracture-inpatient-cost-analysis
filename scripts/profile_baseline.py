"""Annual case mix of the frozen v0.4 cohorts; no re-screening or risk model.

Disease flags describe discharge-diagnosis documentation, not absence of disease
or proven pre-admission comorbidity. All proportions retain their denominators.
"""

from collections import Counter
import csv
import hashlib
import json
import re
import statistics
import numpy as np
from screen_two_scopes import SITES, SCOPE_A, SCOPE_B, norm
from baseline_subtypes import classify_subtype, SUBTYPE_ORDER

from paths import INTER, RESULTS

OUT = RESULTS / "baseline"
VERSION = "baseline-v1.0"
DISEASES = {
    "hypertension": ("高血压有记录", r"高血压", r"围手术期|肺动脉|门脉"),
    "diabetes": ("糖尿病有记录", r"糖尿病", None),
    "coronary": (
        "冠脉疾病或治疗史有记录",
        r"冠心病|冠状动脉粥样硬化|冠状动脉性心脏病|冠状动脉狭窄|心肌梗死|心绞痛|冠状动脉供血不足|急性冠脉综合征|冠状动脉.*支架|冠状动脉.*搭桥",
        r"肌桥",
    ),
    "cerebrovascular": (
        "脑血管病或病史有记录",
        r"脑梗死|脑卒中|脑出血|短暂性脑缺血|缺血性脑血管病|脑血管病",
        r"外伤|创伤",
    ),
    "chronic_renal": ("明确慢性肾病文字记录", r"慢性肾(脏病|病|功能不全|衰竭|炎)", None),
    "copd": ("明确慢性阻塞性肺病记录", r"慢性阻塞性肺", None),
}
UNCERTAIN = r"疑似|可疑|待排|待除外|考虑|可能|家族史|排除诊断"


def disease_evidence(diagnoses):
    result = {}
    for key, (_, pattern, exclude) in DISEASES.items():
        labels = []
        for label in diagnoses:
            text = norm(label)
            if re.search(UNCERTAIN, text) or (exclude and re.search(exclude, text)):
                continue
            if re.search(pattern, text):
                labels.append(label)
        result[key] = list(dict.fromkeys(labels))
    return result


def broad_procedure(r):
    p = r["procedure"]
    site = r["site"]
    if p == "手术栏未记录":
        return "手术栏未记录"
    if site == "胸腰椎":
        if p == "球囊／后凸成形":
            return p
        if p == "椎体成形（未记球囊）":
            return p
        if p.startswith("脊柱"):
            return "脊柱内固定（未记融合／减压）"
        if p.startswith("椎体强化"):
            return "椎体强化合并其他脊柱术式"
        if p.startswith("固定／融合"):
            return "融合／减压相关记录（含组合）"
    else:
        if p in [
            "全髋关节置换",
            "人工股骨头／半髋置换",
            "反向全肩关节置换",
            "全肩关节置换",
            "肱骨头／半肩置换",
        ]:
            return p
        if p in ["全髋表面置换", "部分髋表面置换"]:
            return "髋关节表面置换（全／部分）"
        if p == "多种主要治疗方式并存":
            return "多种主要治疗方式并存"
        if p == "内固定合并外固定":
            return "内固定合并外固定"
        if "内固定" in p or p in ["多种固定方式并存", "切开与闭合复位均有记录"]:
            return "内固定记录（含器械未明确）"
        if p.startswith("外固定"):
            return "外固定记录"
        if p.startswith("手法复位"):
            return "手法复位记录"
    return "其他操作记录／主要治疗未明确"


def dump(path, rows, fields=None):
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    original = json.loads((INTER / "two_scope_payload.json").read_text(encoding="utf-8"))
    records = [
        r
        for r in map(json.loads, (INTER / "two_scope_records.jsonl").open(encoding="utf-8"))
        if r["scope_b"]
    ]
    assert {r["record_id"] for r in records} == {r["record_id"] for r in original["data"]}
    assert len(records) == 11666 and sum(r["scope_a"] for r in records) == 9503
    for r in records:
        r.update(classify_subtype(r))
        r["sex_label"] = {"1": "男", "2": "女"}.get(r["sex"], "未明确")
        r["age_band"] = (
            "50—59岁"
            if r["age"] < 60
            else ("60—69岁" if r["age"] < 70 else ("70—79岁" if r["age"] < 80 else "≥80岁"))
        )
        r["broad_procedure"] = broad_procedure(r)
        r["disease_evidence"] = disease_evidence([r["main_diagnosis"]] + r["other_diagnoses"])
        r["other_diag_n"] = len(r["other_diagnoses"])
        for k in DISEASES:
            r[k] = bool(r["disease_evidence"][k])
    summary_series = []
    detail_series = []
    cells = []

    def add(
        dest,
        scope,
        section,
        key,
        label,
        unit,
        subsets,
        predicate=None,
        field=None,
        stat=None,
        denominator_label=None,
        note="",
    ):
        sid = f"{scope}|{section}|{key}"
        series = dict(
            id=sid,
            scope=scope,
            section=section,
            label=label,
            unit=unit,
            denominator_label=denominator_label or "当年该范围全部纳入住院例次",
            note=note,
            cells=[],
        )
        for year in range(2020, 2026):
            rs = subsets[year]
            n = len(rs)
            if predicate is not None:
                num = sum(bool(predicate(r)) for r in rs)
                den = n
                value = num / den if den else None
            elif field:
                vals = [r[field] for r in rs if r[field] is not None]
                den = len(vals)
                num = None
                if not vals:
                    value = None
                elif stat == "mean":
                    value = statistics.mean(vals)
                elif stat == "sd":
                    value = statistics.stdev(vals) if len(vals) > 1 else None
                elif stat == "median":
                    value = statistics.median(vals)
                else:
                    value = float(np.quantile(vals, 0.25 if stat == "p25" else 0.75))
            else:
                num = n
                den = n
                value = n
            cid = f"{sid}|{year}"
            cells.append(
                dict(id=cid, series_id=sid, year=year, numerator=num, denominator=den, value=value)
            )
            series["cells"].append(cid)
        dest.append(series)

    for scope in [SCOPE_A, SCOPE_B]:
        subset = {
            y: [r for r in records if r["year"] == y and (scope == SCOPE_B or r["scope_a"])]
            for y in range(2020, 2026)
        }
        add(summary_series, scope, "样本与人口学", "n", "纳入住院例次", "例次", subset)
        for label, key in [("平均年龄", "mean"), ("年龄标准差", "sd"), ("年龄中位数", "median")]:
            add(
                summary_series,
                scope,
                "样本与人口学",
                "age_" + key,
                label,
                "岁",
                subset,
                field="age",
                stat=key,
            )
        for band in ["50—59岁", "60—69岁", "70—79岁", "≥80岁"]:
            add(
                summary_series,
                scope,
                "样本与人口学",
                "ageband_" + band,
                band,
                "占比",
                subset,
                predicate=lambda r, b=band: r["age_band"] == b,
            )
        for sex in ["男", "女"]:
            add(
                summary_series,
                scope,
                "样本与人口学",
                "sex_" + sex,
                sex,
                "占比",
                subset,
                predicate=lambda r, s=sex: r["sex_label"] == s,
            )
        for site in SITES[:2] if scope == SCOPE_A else SITES:
            add(
                summary_series,
                scope,
                "骨折部位构成",
                "site_" + site,
                site,
                "占比",
                subset,
                predicate=lambda r, s=site: r["site"] == s,
            )
        for key, label, pred in [
            ("comparable", "可进入明确同术式比较", lambda r: r["procedure_comparable"]),
            ("blank", "全部手术栏空白", lambda r: not r["procedures"]),
            (
                "unclear",
                "有操作记录但术式未充分明确／组合",
                lambda r: bool(r["procedures"]) and not r["procedure_comparable"],
            ),
        ]:
            add(summary_series, scope, "手术记录完整性", key, label, "占比", subset, predicate=pred)
        add(
            summary_series,
            scope,
            "诊断记录完整性",
            "other_n",
            "平均已填其他诊断条数",
            "条",
            subset,
            field="other_diag_n",
            stat="mean",
        )
        add(
            summary_series,
            scope,
            "诊断记录完整性",
            "other_blank",
            "其他诊断10栏全部空白",
            "占比",
            subset,
            predicate=lambda r: not r["other_diagnoses"],
        )
        add(
            summary_series,
            scope,
            "诊断记录完整性",
            "other_full",
            "其他诊断10栏全部填满",
            "占比",
            subset,
            predicate=lambda r: len(r["other_diagnoses"]) == 10,
            note="填满不证明已经截断。",
        )
        for key, (label, _, _) in DISEASES.items():
            add(
                summary_series,
                scope,
                "出院诊断记录（不等同入院前合并症）",
                key,
                label,
                "占比",
                subset,
                predicate=lambda r, k=key: r[k],
                note="未记录不等于无疾病；无入院病情标志。",
            )
        add(
            summary_series,
            scope,
            "骨松与受伤机制记录",
            "osteoporosis",
            "有骨质疏松诊断文字",
            "占比",
            subset,
            predicate=lambda r: r["osteo_diagnosis"],
        )
        for mech in ["有低能量文字证据", "有较高能量提示", "已记录原因，能量未明确", "未明确"]:
            add(
                summary_series,
                scope,
                "骨松与受伤机制记录",
                "mechanism_" + mech,
                mech if mech != "未明确" else "受伤原因未记录",
                "占比",
                subset,
                predicate=lambda r, m=mech: r["mechanism"] == m,
            )
        for label, stat in [
            ("平均住院日", "mean"),
            ("住院日中位数", "median"),
            ("住院日P25", "p25"),
            ("住院日P75", "p75"),
        ]:
            add(
                summary_series,
                scope,
                "诊疗过程（不作入院基线）",
                "los_" + stat,
                label,
                "天",
                subset,
                field="los",
                stat=stat,
            )
    for site in SITES:
        scope = "A、B共用" if site in SITES[:2] else "仅B"
        subset = {
            y: [r for r in records if r["year"] == y and r["site"] == site]
            for y in range(2020, 2026)
        }
        denominator = f"当年{site}全部纳入住院例次"
        add(
            detail_series,
            scope,
            site + "｜样本",
            "n",
            site + "住院例次",
            "例次",
            subset,
            denominator_label=denominator,
        )
        observed = {r["subtype"] for rs in subset.values() for r in rs}
        for subtype in SUBTYPE_ORDER[site]:
            if subtype not in observed:
                continue
            add(
                detail_series,
                scope,
                site + "｜主诊断亚型",
                "subtype_" + subtype,
                subtype,
                "占比",
                subset,
                predicate=lambda r, s=subtype: r["subtype"] == s,
                denominator_label=denominator,
                note="主诊断优先；通用骨松伴骨折才从有效次诊断补位。桡骨的伴尺骨字段参考全部有效诊断。",
            )
        if site != "桡骨远端":
            add(
                detail_series,
                scope,
                site + "｜并存记录",
                "coexisting",
                "同部位不同亚型诊断并存",
                "占比",
                subset,
                predicate=lambda r: r["coexisting_subtypes"],
                denominator_label=denominator,
                note="参考全部有效诊断，不证明每处均为本次新鲜骨折。",
            )
        broad_counts = Counter(r["broad_procedure"] for rs in subset.values() for r in rs)
        for proc, _ in broad_counts.most_common():
            add(
                detail_series,
                scope,
                site + "｜治疗记录大类",
                "broad_" + proc,
                proc,
                "占比",
                subset,
                predicate=lambda r, pr=proc: r["broad_procedure"] == pr,
                denominator_label=denominator,
                note="用于病例构成展示，不改变前期同术式费用的细分组。",
            )
        for key, label, pred in [
            ("comparable", "可进入明确同术式比较", lambda r: r["procedure_comparable"]),
            (
                "unspecified_fix",
                "仅记内固定，器械／方式未明确",
                lambda r: r["procedure"] == "内固定，器械／方式未明确",
            ),
            ("blank", "全部手术栏空白", lambda r: not r["procedures"]),
        ]:
            add(
                detail_series,
                scope,
                site + "｜记录完整性",
                key,
                label,
                "占比",
                subset,
                predicate=pred,
                denominator_label=denominator,
            )
    for series in detail_series:
        series["site"], series["section"] = series["section"].split("｜", 1)
    payload = dict(
        version=VERSION,
        generated_on="2026-10-15",
        cohort_version=original["version"],
        source_n=63050,
        scope_counts={"A": 9503, "B": 11666},
        sources=original["sources"],
        summary_series=summary_series,
        detail_series=detail_series,
        cells=cells,
        sex_mapping={"1": "男", "2": "女"},
        sex_mapping_source="用户于2026-10-15确认",
        raw_fields=["原始年龄", "原始性别编码", "诊断原文", "手术原文", "住院日", "来源文件及行号"],
    )
    (INTER / "baseline_payload.json").write_text(
        json.dumps(payload, ensure_ascii=False), encoding="utf-8"
    )
    with (INTER / "baseline_records.jsonl").open("w", encoding="utf-8") as f:
        for r in records:
            f.write(json.dumps(r, ensure_ascii=False) + "\n")
    rowlabels = {s["id"]: s for s in summary_series + detail_series}
    statrows = []
    for c in cells:
        s = rowlabels[c["series_id"]]
        statrows.append(
            {
                "统计编号": c["id"],
                "研究范围": s["scope"],
                "项目组": s["section"],
                "指标": s["label"],
                "单位": s["unit"],
                "年份": c["year"],
                "分子或例数": c["numerator"],
                "分母或有效例数": c["denominator"],
                "数值": c["value"],
                "分母说明": s["denominator_label"],
                "口径说明": s["note"],
            }
        )
    dump(OUT / "年度构成统计长表.csv", statrows)
    rows = []
    for r in records:
        row = {
            "记录编号": r["record_id"],
            "纳入A": int(r["scope_a"]),
            "纳入B": 1,
            "来源文件": r["source_file"],
            "原表行号": r["source_row"],
            "出院年份": r["year"],
            "出院月份": r["month"],
            "年龄_岁": r["age"],
            "年龄组": r["age_band"],
            "性别原码": r["sex"],
            "性别": r["sex_label"],
            "骨折部位": r["site"],
            "主诊断亚型": r["subtype"],
            "亚型来源": r["subtype_source"],
            "同部位异亚型并存记录": int(r["coexisting_subtypes"]),
            "亚型证据": "；".join(r["subtype_evidence"]),
            "治疗记录大类": r["broad_procedure"],
            "原细分术式": r["procedure"],
            "明确同术式比较": int(r["procedure_comparable"]),
            "全部手术栏空白": int(not r["procedures"]),
            "住院日_天": r["los"],
            "其他诊断填写条数": len(r["other_diagnoses"]),
            "骨松诊断有记录": int(r["osteo_diagnosis"]),
            "受伤机制记录": r["mechanism"],
        }
        for k, (label, _, _) in DISEASES.items():
            row[label] = int(r[k])
            row[label + "依据"] = "；".join(r["disease_evidence"][k])
        rows.append(row)
    dump(OUT / "病例构成变量明细.csv", rows)
    disease_dict = []
    for key in DISEASES:
        counter = Counter(label for r in records for label in r["disease_evidence"][key])
        for label, n in counter.most_common():
            disease_dict.append({"指标": DISEASES[key][0], "诊断原文": label, "匹配住院例次": n})
    dump(OUT / "慢病记录匹配词典.csv", disease_dict)
    summary = dict(
        version=VERSION,
        cohort_version=original["version"],
        scope_counts=payload["scope_counts"],
        source_hash=hashlib.sha256((INTER / "two_scope_records.jsonl").read_bytes()).hexdigest(),
        cohort_ids_sha256=hashlib.sha256(
            "\n".join(sorted(r["record_id"] for r in records)).encode()
        ).hexdigest(),
        sex_counts=dict(Counter(r["sex_label"] for r in records)),
        missing_age=sum(r["age"] is None for r in records),
        missing_los=sum(r["los"] is None for r in records),
        missing_sex=sum(r["sex_label"] == "未明确" for r in records),
        subtype_counts=dict(Counter(r["site"] + "｜" + r["subtype"] for r in records)),
        subtype_source_counts=dict(Counter(r["subtype_source"] for r in records)),
        coexisting_counts=dict(Counter(r["site"] for r in records if r["coexisting_subtypes"])),
        summary_series=len(summary_series),
        detail_series=len(detail_series),
        statistical_cells=len(cells),
    )
    (INTER / "baseline_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()

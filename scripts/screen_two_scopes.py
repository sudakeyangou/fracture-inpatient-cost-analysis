"""Two user-requested age/site cohorts. Site selection does not establish etiology.

Writes encounter classifications and descriptive statistics to the local run directory.
"""

from collections import Counter
from decimal import Decimal, ROUND_HALF_UP
import csv
import json
import re
import numpy as np
from clinical_text import code_group, diagnosis_info, has, norm
from paths import INTER, RESULTS, SOURCE_FILES

OUT = RESULTS / "screening"
VERSION = "v0.4-two-scopes-1"
SITES = ["胸腰椎", "髋部", "桡骨远端", "肱骨近端", "骨盆／骶骨"]
SCOPE_A = "A 胸腰椎＋髋部"
SCOPE_B = "B 扩展常见部位"


def info(label):
    d = diagnosis_info(label)
    s = norm(label)
    sites = set(d["groups"]) & {"胸腰椎", "髋部", "颈椎"}
    if d["fracture"]:
        if has(
            r"桡骨(远端|下端|茎突)|桡尺骨(远端|下端)|尺桡骨(远端|下端)|尺骨和桡骨下端|巴顿.*骨折|史密斯.*骨折",
            s,
        ):
            sites.add("桡骨远端")
        if has(r"肱骨(近端|上端|外科颈|解剖颈|颈|头|大结节|小结节)", s):
            sites.add("肱骨近端")
        if has(r"骨盆|骶骨|耻骨|坐骨|髂骨|髋臼", s):
            sites.add("骨盆／骶骨")
    d["sites"] = sites
    # Preserve finer spine location for the old-fracture conflict check.
    d["spine_regions"] = ({"胸"} if "胸椎" in s else set()) | ({"腰"} if "腰椎" in s else set())
    if has(r"胸腰椎|胸腰段", s):
        d["spine_regions"] |= {"胸", "腰"}
    return d


def code_site(code):
    if re.match(r"S52\.[56]", code):
        return "桡骨远端"
    if re.match(r"S42\.2", code):
        return "肱骨近端"
    if re.match(r"S32\.[1345]", code) or code in {"S32.701", "S32.801", "S32.802"}:
        return "骨盆／骶骨"
    if code in {"S32.702", "S32.712"}:
        return "胸腰椎"
    return code_group(code)


def procedure_group(procs, site, main_label=""):
    """Only documented treatment, route and implant descriptors are harmonized.
    Generic descriptors do not prove a specific implant. Adjuvant codes are not
    counted as separate operations. All unclassified rows remain in overall costs.
    """
    if not procs:
        return "手术栏未记录", False
    ps = [norm(p) for p in procs]
    s = "；".join(ps)
    if site == "胸腰椎":
        spine_ps = [p for p in ps if has(r"椎|脊柱", p)]
        balloon = any(has(r"球囊|后凸成形", p) for p in spine_ps)
        cement = any(has(r"椎体.*(成形|强化|增强)", p) for p in spine_ps)
        fixation = any(has(r"(椎|脊柱).*(内固定|融合)|椎弓根", p) for p in spine_ps)
        decomp = any(has(r"减压|椎板切除|髓核切除|间盘切除", p) for p in spine_ps)
        if (balloon or cement) and (fixation or decomp):
            return "椎体强化＋固定／融合／减压", False
        if balloon:
            return "球囊／后凸成形", True
        if cement:
            return "椎体成形（未记球囊）", True
        if fixation and not decomp and not any("融合" in p for p in spine_ps):
            fixing = [p for p in spine_ps if has(r"内固定|椎弓根", p)]
            opened = any(has(r"切开|开放性复位", p) for p in fixing)
            percutaneous = any(has(r"经皮.*内固定", p) for p in fixing)
            if opened and not percutaneous:
                return "脊柱骨折切开复位内固定（未记融合／减压）", True
            if percutaneous and not opened:
                return "脊柱骨折经皮内固定（未记融合／减压）", True
            return "脊柱内固定，入路未明确", False
        if fixation or decomp:
            return "固定／融合／减压组合待细分", False
    if site in ["髋部", "肱骨近端"]:
        if site == "髋部":
            total = any(has(r"全髋关节置换", p) for p in ps)
            resurf = any(has(r"全髋关节表面置换术|髋关节表面置换,全部", p) for p in ps)
            partial_surface = any(has(r"髋关节表面置换.*部分", p) for p in ps)
            half = any(has(r"人工.*股骨头.*置换|髋关节部分置换", p) for p in ps)
            arth = [
                ("全髋关节置换", total),
                ("全髋表面置换", resurf),
                ("人工股骨头／半髋置换", half),
                ("部分髋表面置换", partial_surface),
            ]
            bone = r"股骨"
        else:
            reverse = any(has(r"反向.*肩关节.*置换", p) for p in ps)
            total = any(has(r"全肩关节.*置换", p) and "反向" not in p for p in ps)
            half = any(has(r"肱骨头.*置换|肩关节部分置换", p) for p in ps)
            arth = [
                ("反向全肩关节置换", reverse),
                ("全肩关节置换", total),
                ("肱骨头／半肩置换", half),
            ]
            bone = r"肱骨"
        types = [name for name, matched in arth if matched]
        has_fix = any(has(bone + r".*(内固定|髓内针|髓内钉)", p) for p in ps)
        if len(types) > 1 or (types and has_fix):
            return "多种主要治疗方式并存", False
        if types:
            return types[0], True
    if site in ["髋部", "桡骨远端", "肱骨近端", "骨盆／骶骨"]:
        bone = {
            "髋部": r"股骨",
            "桡骨远端": r"桡骨|桡尺骨|尺桡骨",
            "肱骨近端": r"肱骨",
            "骨盆／骶骨": r"骨盆|骶骨|耻骨|坐骨|髂骨|髋臼",
        }[site]
        relevant = [p for p in ps if has(bone, p)]
        rs = "；".join(relevant)
        materials = []
        for name, pat in [
            ("髓内钉", r"髓内针|髓内钉"),
            ("钢板", r"钢板"),
            ("螺钉", r"螺钉"),
            ("钢针", r"钢针|克氏针"),
        ]:
            if has(pat, rs):
                materials.append(name)
        # Generic operation codes accompanying a more specific operation are
        # supplementary descriptors, but two specific implants remain ambiguous.
        if len(materials) > 1:
            return "多种固定方式并存", False
        external = has(r"外固定", rs)
        internal = has(r"内固定|髓内针|髓内钉", rs)
        if external and internal:
            return "内固定合并外固定", False
        if materials and internal:
            matched = [
                p
                for p in relevant
                if has(
                    {
                        "髓内钉": r"髓内针|髓内钉",
                        "钢板": "钢板",
                        "螺钉": "螺钉",
                        "钢针": r"钢针|克氏针",
                    }[materials[0]],
                    p,
                )
            ]
            op = "；".join(matched)
            open_ = has(r"切开|开放性复位", op)
            closed = has(r"闭合", op)
            if open_ and closed:
                return "切开与闭合复位均有记录", False
            route = "切开复位" if open_ else ("闭合复位" if closed else "复位方式未明")
            prefix = (
                ("髋臼" if "髋臼" in main_label else "骨盆环／骶骨") if site == "骨盆／骶骨" else ""
            )
            return prefix + route + materials[0] + "内固定", bool(open_ or closed)
        if internal:
            return "内固定，器械／方式未明确", False
        if external:
            return "外固定，方式待细分", False
        if has(r"手法整复|手法复位", rs):
            return "手法复位（有操作记录）", True
    if has(r"石膏|夹板|牵引", s):
        return "仅牵引／石膏等记录，治疗方式未核定", False
    return "其他操作／主要术式未明确", False


def screen(r):
    ds = [info(r["main_diagnosis"])] + [info(x) for x in r["other_diagnoses"]]
    main = ds[0]
    active = [d for d in ds if d["active"]]
    active_sites = set().union(*(d["sites"] for d in active)) if active else set()
    target = active_sites & set(SITES)
    procs = "；".join(r["procedures"])
    related = (
        any(d["sites"] or d["osteo_fracture"] or d["generic_path"] or d["shape"] for d in ds)
        or any(d["fracture"] and has(r"桡|肱|脊柱|椎|股骨|骨盆|骶|髋臼", d["label"]) for d in ds)
        or ("骨骺分离" in main["label"] and code_site(r["diagnosis_code"]) in SITES)
        or has(r"椎.*(成形|骨折)|股骨头.*置换|髋关节.*置换", procs)
    )
    site = next(iter(main["sites"] & set(SITES))) if len(main["sites"] & set(SITES)) == 1 else ""
    if not site and len(target) == 1:
        site = next(iter(target))
    status = "范围外"
    reasons = []
    if r["age"] is None or r["age"] < 50:
        status = "年龄不足"
        reasons = ["年龄不足50岁或缺失"]
    elif not related:
        reasons = ["未见研究部位骨折提示"]
    elif r["exact_duplicate_of"]:
        status = "排除"
        reasons = ["完全重复记录"]
    elif r["visit_key_conflict"]:
        status = "信息不足"
        reasons = ["住院识别字段冲突"]
    elif not r["discharge_date"] or not "2020-01-01" <= r["discharge_date"] <= "2025-10-31":
        status = "排除"
        reasons = ["日期不在资料范围"]
    elif "颈椎" in active_sites:
        status = "排除"
        reasons = ["有颈椎骨折，本研究不纳入"]
    elif main["old"]:
        status = "信息不足" if target else "排除"
        reasons = ["主诊断为陈旧骨折或愈合障碍／后遗症"]
    elif main["postop"] or has(
        r"取除.*内固定|内固定.*(感染|障碍)|假体.*(感染|障碍|松动|脱位)|置换术后",
        norm(main["label"]),
    ):
        status = "排除"
        reasons = ["术后／取内固定／返修目的住院"]
    elif main["tumor_fracture"]:
        status = "排除"
        reasons = ["明确肿瘤相关骨折"]
    elif main["peri"]:
        status = "排除"
        reasons = ["假体／植入物周围骨折"]
    elif main["generic_path"] and not main["osteo_fracture"]:
        status = "信息不足"
        reasons = ["病理性骨折病因未明确"]
    elif main["uncertain"]:
        status = "信息不足"
        reasons = ["主诊断骨折不确定"]
    elif "骨骺分离" in main["label"]:
        status = "信息不足"
        reasons = ["骨骺分离诊断与年龄不符，不能按编码直接认定"]
    elif len(target) > 1:
        status = "信息不足"
        reasons = ["多个研究部位骨折并存，本次与陈旧关系不清，按复杂病例单列"]
    elif main["active"] and len(main["sites"]) == 1 and site:
        status = "纳入比较"
        reasons = ["主诊断明确研究部位骨折"]
    elif (
        main["osteo_fracture"]
        and len(target) == 1
        and not has(r"肱|桡|尺|胫|腓|股骨|骨盆|髋臼|腕|踝|肋|骶|尾|锁骨", main["label"])
    ):
        status = "纳入比较"
        reasons = ["主诊断骨松伴骨折，其他诊断明确研究部位"]
    elif target:
        status = "信息不足"
        reasons = ["目标骨折仅见其他诊断，本次住院目的不明确"]
    elif any(d["osteo_fracture"] or d["generic_path"] for d in ds):
        status = "信息不足"
        reasons = ["骨折部位或病因不明确"]
    elif any(
        d["fracture"] and has(r"桡|肱|股骨|脊柱|椎", d["label"]) and not d["sites"] for d in ds
    ):
        # Explicit non-target anatomy is out of scope, while unspecified anatomy
        # remains separately traceable, never promoted from the operation alone.
        explicit_non = has(
            r"骨干|股骨干|股骨远端|肱骨干|肱骨远端|肱骨下端|髁|桡骨干|桡骨头|横突|棘突|尾骨",
            main["label"],
        )
        status = "范围外" if explicit_non else "信息不足"
        reasons = ["明确非研究解剖部位" if explicit_non else "骨折部位不够明确"]
    else:
        status = "范围外"
        reasons = ["未见明确研究部位骨折，手术本身不证明骨折"]
    if status == "纳入比较":
        flags = []
        cg = code_site(r["diagnosis_code"])
        if cg in SITES + ["颈椎"] and cg != site:
            flags.append("诊断编码与文字部位冲突")
        if any(d["mixed_structure"] for d in ds):
            flags.append("椎体与附属结构混合骨折")
        if any(d["tumor_fracture"] or d["peri"] for d in ds[1:]):
            flags.append("其他诊断有肿瘤性或假体周围骨折")
        tumor_pattern = {
            "胸腰椎": r"(椎|脊柱).*(恶性肿瘤|继发.*肿瘤|转移|肿瘤)",
            "髋部": r"(股骨|髋).*(肿瘤|转移)",
            "桡骨远端": r"桡骨.*(肿瘤|转移)",
            "肱骨近端": r"肱骨.*(肿瘤|转移)",
            "骨盆／骶骨": r"(骨盆|骶骨|耻骨|坐骨|髂骨|髋臼).*(肿瘤|转移)",
        }[site]
        if any(has(tumor_pattern + r"|骨髓瘤|骨继发恶性肿瘤", d["label"]) for d in ds):
            flags.append("同骨骼部位肿瘤或骨髓瘤证据，病因未明")
        current_spine_regions = set().union(
            *(d["spine_regions"] for d in active if "胸腰椎" in d["sites"])
        )
        for d in ds[1:]:
            if not d["old"]:
                continue
            if site == "胸腰椎" and "脊柱部位待定" in d["groups"]:
                flags.append("陈旧脊柱骨折部位未明，不能确定是否同部位")
                break
            if site not in d["sites"]:
                oldbone = {"髋部": r"股骨", "桡骨远端": r"桡骨", "肱骨近端": r"肱骨"}.get(site)
                different = {
                    "髋部": r"股骨干|股骨远端|股骨下端|股骨髁",
                    "桡骨远端": r"桡骨干|桡骨骨干|桡骨头|桡骨近端|桡骨上端",
                    "肱骨近端": r"肱骨干|肱骨骨干|肱骨远端|肱骨下端|肱骨.*髁|肱骨小头",
                }.get(site)
                if oldbone and has(oldbone, d["label"]) and not has(different, d["label"]):
                    flags.append("同骨骼陈旧骨折未明确节段，不能确定是否同部位")
                    break
            if site not in d["sites"]:
                continue
            if (
                site == "胸腰椎"
                and current_spine_regions
                and d["spine_regions"]
                and not current_spine_regions & d["spine_regions"]
            ):
                continue
            flags.append("同部位陈旧／愈合障碍诊断并存")
            break
        other = [d for d in active if not d["sites"] and not d["generic_path"] and not d["postop"]]
        # An associated distal ulna / styloid fracture is one wrist injury group.
        if site == "桡骨远端":
            other = [d for d in other if not has(r"尺骨(茎突|远端|下端).*骨折", d["label"])]
        if other:
            flags.append("合并其他或未定位骨折，不能排除多发伤")
        if any(
            has(
                r"多发伤|多处损伤|多发性损伤|颅内.*(出血|损伤|血肿)|创伤性蛛网膜下腔出血|脑挫|肺挫伤|硬膜.*血肿|脾破裂|肝破裂",
                d["label"],
            )
            for d in ds
        ):
            flags.append("严重合并伤提示")
        if any(
            has(
                r"内固定.*(感染|障碍|断裂|松动)|假体.*(感染|障碍|松动|脱位)|骨折.*植入.*感染",
                d["label"],
            )
            for d in ds[1:]
        ):
            flags.append("内固定／假体并发症，住院目的待定")
        if has(r"翻修|再融合", procs.replace("融合或再融合", "融合")):
            flags.append("明确翻修／再融合操作")
        if any(
            has(
                r"内固定.*(取出|取除|去除)|取出.*内固定|取除.*内固定|去除.*内固定|椎骨.*取出|髋.*假体.*取出",
                p,
            )
            for p in r["procedures"]
        ):
            flags.append("骨内固定／假体取出操作")
        if flags:
            status = "信息不足"
            reasons += flags
    mechanism = "未明确"
    injury = norm(r["injury_description"])
    if has(r"同一平面|平地|站立位跌倒|无明显外伤|无外伤", injury):
        mechanism = "有低能量文字证据"
    elif has(r"高处|高空|房屋|建筑结构|脚手架|梯子|车祸|机动车|交通事故|车辆.*碰撞", injury):
        mechanism = "有较高能量提示"
    elif injury:
        mechanism = "已记录原因，能量未明确"
    proc, comparable = (
        procedure_group(r["procedures"], site, r["main_diagnosis"])
        if site
        else ("部位未明确", False)
    )
    if status == "纳入比较" and (r["cost"] is None or r["cost"] <= 0):
        status = "信息不足"
        reasons.append("总费用缺失或非正数")
    return dict(
        status=status,
        reason="；".join(reasons),
        site=site,
        related=related,
        procedure=proc,
        procedure_comparable=comparable,
        mechanism=mechanism,
        osteo_diagnosis=any("骨质疏松" in d["label"] for d in ds),
        scope_a=status == "纳入比较" and site in SITES[:2],
        scope_b=status == "纳入比较",
    )


def money(x):
    return float((Decimal(str(x)) / 100).quantize(Decimal(".01"), rounding=ROUND_HALF_UP))


def describe(rows):
    if not rows:
        return dict(n=0, mean=None, median=None, p25=None, p75=None, start=None, end=None)
    c = np.rint(np.array([r["cost"] for r in rows]) * 100).astype(np.int64)
    return dict(
        n=len(c),
        mean=money(Decimal(int(c.sum())) / len(c)),
        median=money(np.median(c)),
        p25=money(np.quantile(c, 0.25)),
        p75=money(np.quantile(c, 0.75)),
        start=rows[0]["index"],
        end=rows[-1]["index"],
    )


def dump_csv(path, rows, fields=None):
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or (list(rows[0]) if rows else []))
        w.writeheader()
        w.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    records = [json.loads(x) for x in (INTER / "records.jsonl").open(encoding="utf-8")]
    allrows = [dict(r, **screen(r)) for r in records]
    included = [r for r in allrows if r["status"] == "纳入比较"]
    included.sort(key=lambda r: (r["year"], SITES.index(r["site"]), r["procedure"], r["record_id"]))
    data = []
    fields = [
        "record_id",
        "site",
        "procedure",
        "procedure_comparable",
        "year",
        "discharge_date",
        "cost",
        "source_file",
        "source_row",
        "age",
        "osteo_diagnosis",
        "mechanism",
    ]
    for i, r in enumerate(included):
        r["index"] = i
        data.append({**{k: r[k] for k in fields}, "index": i})
    overall = []
    for scope in [SCOPE_A, SCOPE_B]:
        for year in range(2020, 2026):
            rs = [r for r in included if r["year"] == year and (scope == SCOPE_B or r["scope_a"])]
            assert not rs or rs[-1]["index"] - rs[0]["index"] + 1 == len(rs)
            overall.append(dict(scope=scope, year=year, **describe(rs)))
    surgery = []
    combinations = sorted(
        {(r["site"], r["procedure"]) for r in included if r["procedure_comparable"]},
        key=lambda x: (SITES.index(x[0]), x[1]),
    )
    for site, proc in combinations:
        for year in range(2020, 2026):
            rs = [
                r
                for r in included
                if r["year"] == year
                and r["site"] == site
                and r["procedure"] == proc
                and r["procedure_comparable"]
            ]
            assert not rs or rs[-1]["index"] - rs[0]["index"] + 1 == len(rs)
            surgery.append(
                dict(
                    scope="A、B共用" if site in SITES[:2] else "仅B",
                    site=site,
                    procedure=proc,
                    year=year,
                    **describe(rs),
                )
            )
    coverage = [
        dict(site=s, procedure=p, n=n, comparable=c)
        for (s, p, c), n in sorted(
            Counter(
                (r["site"], r["procedure"], r["procedure_comparable"]) for r in included
            ).items(),
            key=lambda x: (SITES.index(x[0][0]), -x[1]),
        )
    ]
    annual_coverage = []
    for site in SITES:
        for year in range(2020, 2026):
            rs = [r for r in included if r["site"] == site and r["year"] == year]
            annual_coverage.append(
                {
                    "部位": site,
                    "年份": year,
                    "总体住院例次": len(rs),
                    "可分入明确术式例次": sum(r["procedure_comparable"] for r in rs),
                    "手术栏未记录例次": sum(not r["procedures"] for r in rs),
                    "其他术式不明确或组合例次": sum(
                        bool(r["procedures"]) and not r["procedure_comparable"] for r in rs
                    ),
                }
            )
    summary = dict(
        source_n=len(records),
        included_n=len(included),
        scope_a_n=sum(r["scope_a"] for r in included),
        scope_b_n=len(included),
        site_counts=dict(Counter(r["site"] for r in included)),
        status_counts=dict(Counter(r["status"] for r in allrows)),
        age_eligible_related_status=dict(
            Counter(
                r["status"]
                for r in allrows
                if r["age"] is not None and r["age"] >= 50 and r["related"]
            )
        ),
        info_reasons=dict(Counter(r["reason"] for r in allrows if r["status"] == "信息不足")),
        no_osteo_diagnosis=sum(not r["osteo_diagnosis"] for r in included),
        high_energy_hint=sum(r["mechanism"] == "有较高能量提示" for r in included),
        surgery_comparable_n=sum(r["procedure_comparable"] for r in included),
        no_procedure_n=sum(not r["procedures"] for r in included),
    )
    payload = dict(
        version=VERSION,
        generated_on="2026-10-15",
        summary=summary,
        data=data,
        overall=overall,
        surgery=surgery,
        coverage=coverage,
        annual_coverage=annual_coverage,
        sources=SOURCE_FILES,
    )
    (INTER / "two_scope_payload.json").write_text(
        json.dumps(payload, ensure_ascii=False), encoding="utf-8"
    )
    (OUT / "两套范围筛选摘要.json").write_text(
        json.dumps({k: v for k, v in payload.items() if k != "data"}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    with (INTER / "two_scope_records.jsonl").open("w", encoding="utf-8") as f:
        for r in allrows:
            f.write(json.dumps(r, ensure_ascii=False) + "\n")

    def row(r):
        return {
            "记录编号": r["record_id"],
            "来源文件": r["source_file"],
            "原始行号": r["source_row"],
            "筛选结论": r["status"],
            "判定原因": r["reason"],
            "纳入A": int(r["scope_a"]),
            "纳入B": int(r["scope_b"]),
            "部位": r["site"],
            "年龄": r["age"],
            "出院日期": r["discharge_date"],
            "年份": r["year"],
            "月份": r["month"],
            "主诊断编码": r["diagnosis_code"],
            "主诊断": r["main_diagnosis"],
            "其他诊断": "；".join(r["other_diagnoses"]),
            "全部操作": "；".join(r["procedures"]),
            "术式分组": r["procedure"],
            "可进入同术式比较": int(r["procedure_comparable"] and r["scope_b"]),
            "总费用_元": r["cost"],
            "骨松诊断记录": "有" if r["osteo_diagnosis"] else "未记录",
            "受伤机制标记": r["mechanism"],
            "受伤原因原文": r["injury_description"],
            "规则版本": VERSION,
        }

    dump_csv(OUT / "纳入病例明细_两套范围.csv", [row(r) for r in included])
    dump_csv(
        OUT / "未纳入记录及原因.csv",
        [
            row(r)
            for r in allrows
            if r["age"] is not None and r["age"] >= 50 and r["related"] and not r["scope_b"]
        ],
    )

    def stats_row(d):
        return {
            "研究范围": d["scope"],
            **({"部位": d["site"], "术式分组": d["procedure"]} if "site" in d else {}),
            "年份": d["year"],
            "覆盖月份": "1—10月" if d["year"] == 2025 else "1—12月",
            "住院例次": d["n"],
            "平均总费用_元": d["mean"],
            "中位总费用_元": d["median"],
            "费用P25_元": d["p25"],
            "费用P75_元": d["p75"],
            "样本提示": "无记录" if d["n"] == 0 else ("少于10例，仅描述" if d["n"] < 10 else ""),
        }

    dump_csv(OUT / "总体费用年度比较.csv", [stats_row(d) for d in overall])
    dump_csv(OUT / "相同部位术式年度比较.csv", [stats_row(d) for d in surgery])
    dump_csv(
        OUT / "术式分组覆盖.csv",
        [
            {
                "部位": d["site"],
                "术式分组": d["procedure"],
                "住院例次": d["n"],
                "可进入同术式比较": "是" if d["comparable"] else "否",
            }
            for d in coverage
        ],
    )
    dump_csv(OUT / "各年各部位术式记录完整性.csv", annual_coverage)
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()

"""Describe recorded fracture anatomy within the already selected cohorts.

This module neither selects admissions nor infers etiology or severity. ``active``
reuses the screening text rule: no explicit old/uncertain/postoperative wording.
It does not establish that every recorded fracture is fresh or simultaneous.
"""

import re

from screen_two_scopes import info, norm


SUBTYPE_ORDER = {
    "胸腰椎": ["胸椎", "腰椎", "胸腰均有记录", "椎体部位未细分"],
    "髋部": ["股骨颈", "转子间", "转子下", "多亚型记录并存", "髋部未细分"],
    "桡骨远端": ["有伴尺骨骨折记录", "未记录伴尺骨骨折"],
    "肱骨近端": ["肱骨颈", "肱骨头／结节", "颈与头／结节记录并存", "近端未细分"],
    "骨盆／骶骨": ["髋臼", "骨盆环／骶骨明确部位", "髋臼与环／骶部位记录并存", "骨盆未细分"],
}

_ULNA_DISTAL = re.compile(
    r"尺骨(?:茎突|远端|下端)|桡尺骨(?:远端|下端)|尺桡骨(?:远端|下端)"
    r"|尺骨和桡骨下端|尺骨桡骨远端"
)


def _anatomic_components(site, diagnoses):
    """Return only explicitly recorded specific anatomy, not generic labels."""
    text = "；".join(norm(d["label"]) for d in diagnoses)
    if site == "胸腰椎":
        return set().union(*(d["spine_regions"] for d in diagnoses)) if diagnoses else set()
    patterns = {
        "髋部": [("股骨颈", r"股骨颈"), ("转子间", r"股骨转子间"), ("转子下", r"股骨转子下")],
        "肱骨近端": [
            ("颈", r"肱骨(?:外科颈|解剖颈|颈)"),
            ("头／结节", r"肱骨(?:头|大结节|小结节)"),
        ],
        "骨盆／骶骨": [("髋臼", r"髋臼"), ("环／骶", r"骶骨|髂骨|耻骨|坐骨")],
    }
    return {name for name, pattern in patterns.get(site, []) if re.search(pattern, text)}


def _subtype_label(site, components):
    if site == "胸腰椎":
        if len(components) > 1:
            return "胸腰均有记录"
        return {"胸": "胸椎", "腰": "腰椎"}.get(next(iter(components), ""), "椎体部位未细分")
    if site == "髋部":
        return "多亚型记录并存" if len(components) > 1 else next(iter(components), "髋部未细分")
    if site == "肱骨近端":
        if len(components) > 1:
            return "颈与头／结节记录并存"
        return {"颈": "肱骨颈", "头／结节": "肱骨头／结节"}.get(
            next(iter(components), ""), "近端未细分"
        )
    if site == "骨盆／骶骨":
        if len(components) > 1:
            return "髋臼与环／骶部位记录并存"
        return {"髋臼": "髋臼", "环／骶": "骨盆环／骶骨明确部位"}.get(
            next(iter(components), ""), "骨盆未细分"
        )
    raise ValueError(f"不支持的已入选部位：{site}")


def classify_subtype(r):
    """Return anatomy descriptors without changing an admission's eligibility.

    Main diagnosis takes priority. Only a generic osteoporosis-with-fracture
    main diagnosis may use same-site active secondary diagnoses as its source.
    The distal-radius descriptor is the exception: associated distal-ulna
    documentation can also be supplied by an active secondary diagnosis.

    ``coexisting_subtypes`` uses all same-site active diagnosis labels and means
    that different anatomical descriptors coexist in the export. It does not
    prove multiple fresh fractures, injury count, or fracture severity. For the
    wrist, associated ulna is already the subtype descriptor, so this separate
    flag remains False. Generic pelvis wording never establishes ring anatomy.

    ``subtype_evidence`` retains source wording supporting the primary subtype
    and any same-site coexistence flag; it is not a list of adjudicated injuries.
    """
    site = r["site"]
    if site not in SUBTYPE_ORDER:
        raise ValueError(f"不支持的已入选部位：{site}")
    main = info(r["main_diagnosis"])
    secondary = [info(label) for label in r.get("other_diagnoses", [])]
    same_site = [d for d in [main] + secondary if d["active"] and site in d["sites"]]

    if main["active"] and site in main["sites"]:
        sources = [main]
        source_name = "主要诊断"
    elif main["active"] and main["osteo_fracture"] and not main["sites"]:
        sources = [d for d in secondary if d["active"] and site in d["sites"]]
        source_name = "其他诊断补充（主诊断为通用骨松伴骨折）"
    else:
        sources = []
        source_name = "主诊断未能提供亚型"

    evidence = [main["label"]] if source_name.startswith("其他诊断补充") else []
    evidence.extend(d["label"] for d in same_site)
    if site == "桡骨远端":
        ulna = [
            d for d in [main] + secondary if d["active"] and _ULNA_DISTAL.search(norm(d["label"]))
        ]
        subtype = "有伴尺骨骨折记录" if ulna else "未记录伴尺骨骨折"
        if ulna and source_name == "主要诊断" and not _ULNA_DISTAL.search(norm(main["label"])):
            source_name = "主要诊断＋其他诊断伴尺骨记录"
        evidence.extend(d["label"] for d in ulna)
        coexistence = False
    else:
        subtype = _subtype_label(site, _anatomic_components(site, sources))
        coexistence = len(_anatomic_components(site, same_site)) > 1

    return {
        "subtype": subtype,
        "subtype_source": source_name,
        "coexisting_subtypes": coexistence,
        "subtype_evidence": list(dict.fromkeys(evidence)),
    }

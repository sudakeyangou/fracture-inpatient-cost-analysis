"""Chinese diagnosis normalization and site recognition shared by the screening rules."""

import re
import unicodedata


def norm(s):
    return re.sub(r"\s+", "", unicodedata.normalize("NFKC", s)).replace("粗隆", "转子")


def has(pattern, s):
    return bool(re.search(pattern, s))


def diagnosis_info(label):
    s = norm(label)
    groups = set()
    subtype = []
    fracture = "骨折" in s
    shape = has(r"(椎|脊柱).*(楔形|塌陷|压缩)", s) and not fracture
    if fracture:
        if "股骨颈" in s:
            groups.add("髋部")
            subtype.append("股骨颈")
        if has(r"转子间", s):
            groups.add("髋部")
            subtype.append("转子间")
        if has(r"转子下", s):
            groups.add("髋部")
            subtype.append("转子下")
        if has(r"颈椎|寰椎|枢椎|齿状突|齿突", s):
            groups.add("颈椎")
            subtype.append("颈椎")
        if has(r"胸椎|胸腰椎|胸腰段", s):
            groups.add("胸腰椎")
            subtype.append("胸椎或胸腰段")
        if "腰椎" in s:
            groups.add("胸腰椎")
            subtype.append("腰椎")
        if not groups and has(r"椎体|脊柱|腰骶|脊椎|椎骨|颈部", s):
            groups.add("脊柱部位待定")
        if not groups and has(r"股骨头|大转子|小转子|股骨近端|髋部|经大转子", s):
            groups.add("髋部边界")
        if has(r"骶骨|尾骨", s):
            groups.add("骶尾骨")
        mixed_structure = bool(
            groups and has(r"横突|棘突", s) and has(r"椎体|压缩|爆裂|合并|伴", s)
        )
        if groups and has(r"横突|棘突", s) and not mixed_structure:
            groups = {"孤立附属结构候选"}
            subtype = ["横突或棘突"]
    else:
        mixed_structure = False
    old = has(r"陈旧|不连接|不愈合|延迟愈合|畸形愈合|连接不正|后遗症|已愈合|骨折史|既往", s)
    uncertain = has(r"疑似|考虑|待排|排除|可能|\?", s)
    osteo_fracture = "骨质疏松" in s and fracture
    generic_path = "病理性骨折" in s
    tumor_fracture = has(r"肿瘤.*骨折|骨折.*肿瘤", s)
    peri = has(r"假体周围|内固定.*周围.*骨折|植入物.*后.*骨折", s)
    postop = has(
        r"骨折术后|取除骨折内固定|骨折治疗后恢复|骨折外固定装置|骨折内固定.*(障碍|感染|疼痛)|骨折板.*随诊",
        s,
    )
    return {
        "label": label,
        "groups": sorted(groups),
        "subtype": subtype,
        "fracture": fracture,
        "shape": shape,
        "old": old,
        "uncertain": uncertain,
        "osteo_fracture": osteo_fracture,
        "generic_path": generic_path,
        "tumor_fracture": tumor_fracture,
        "peri": peri,
        "postop": postop,
        "mixed_structure": mixed_structure,
        "active": fracture and not old and not uncertain and not postop,
    }


def code_group(code):
    if re.match(r"S72\.[012]", code):
        return "髋部"
    if re.match(r"S22\.[01]|S32\.0", code):
        return "胸腰椎"
    if re.match(r"S12\.", code):
        return "颈椎"
    if code.startswith("T08"):
        return "脊柱部位待定"
    return ""

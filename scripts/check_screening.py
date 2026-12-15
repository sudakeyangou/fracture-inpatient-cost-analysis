"""Regression tests for screening rules with constructed examples."""

import copy

import screen_two_scopes as model


def main():
    base = {
        "main_diagnosis": "股骨颈骨折",
        "other_diagnoses": [],
        "procedures": [],
        "diagnosis_code": "",
        "age": 70,
        "discharge_date": "2024-05-02",
        "exact_duplicate_of": "",
        "visit_key_conflict": False,
        "injury_description": "",
        "cost": 50000,
    }

    def case(main, others=None, procedures=None, **kwargs):
        r = copy.deepcopy(base)
        r.update(
            main_diagnosis=main, other_diagnoses=others or [], procedures=procedures or [], **kwargs
        )
        return model.screen(r)

    tests = [
        ("age50", case("股骨颈骨折", age=50)["scope_a"]),
        ("age49", case("股骨颈骨折", age=49)["status"] == "年龄不足"),
        ("no osteoporosis code required", case("股骨颈骨折")["scope_b"]),
        ("cervical excluded", case("枢椎齿状突骨折")["status"] == "排除"),
        ("cervical and hip", not case("股骨颈骨折", ["颈椎骨折"])["scope_b"]),
        ("surgical neck retained", case("肱骨外科颈骨折")["scope_b"]),
        ("humeral head", case("肱骨头骨折")["site"] == "肱骨近端"),
        ("capitellum excluded", not case("肱骨小头骨折")["scope_b"]),
        ("humeral shaft excluded", not case("肱骨干骨折")["scope_b"]),
        ("distal forearm compound", case("尺骨和桡骨下端均骨折")["scope_b"]),
        ("radial distal with ulnar styloid", case("桡骨远端骨折", ["尺骨茎突骨折"])["scope_b"]),
        ("radial styloid distal", case("桡骨茎突骨折")["scope_b"]),
        ("Barton distal", case("巴顿骨折")["scope_b"]),
        ("Smith distal", case("史密斯骨折")["scope_b"]),
        ("ulna alone excluded", not case("尺骨茎突骨折")["scope_b"]),
        ("radial head excluded", not case("桡骨头骨折")["scope_b"]),
        ("radius site unspecified", not case("桡骨骨折")["scope_b"]),
        ("sacrum retained", case("骶骨骨折")["scope_b"]),
        ("coccyx excluded", not case("尾骨骨折")["scope_b"]),
        ("pelvic components one encounter", case("耻骨骨折", ["骶骨骨折", "髂骨骨折"])["scope_b"]),
        ("acetabulum retained", case("髋臼骨折")["scope_b"]),
        ("transverse process excluded", not case("腰椎横突骨折")["scope_b"]),
        (
            "bone graft not pelvic fracture",
            not case("腰椎退行性变", procedures=["髂骨植骨术"])["scope_b"],
        ),
        (
            "osteofracture location secondary",
            case("骨质疏松伴有病理性骨折", ["腰椎骨折"])["scope_a"],
        ),
        (
            "augmentation alone not location",
            not case("骨质疏松伴有病理性骨折", procedures=["经皮椎体球囊扩张成形术"])["scope_b"],
        ),
        (
            "nonfracture augmentation",
            not case("脊柱血管瘤", procedures=["经皮椎体球囊扩张成形术"])["scope_b"],
        ),
        ("secondary alone", not case("膝关节病", ["胸椎骨折"])["scope_b"]),
        ("old separate spine region", case("胸椎压缩性骨折", ["陈旧性腰椎骨折"])["scope_a"]),
        ("old same spine region", not case("腰椎压缩性骨折", ["陈旧性腰椎骨折"])["scope_b"]),
        ("old unspecified spine region", not case("腰椎压缩性骨折", ["陈旧性脊柱骨折"])["scope_b"]),
        (
            "old overlaps secondary current spine",
            not case("胸椎骨折", ["腰椎骨折", "陈旧性腰椎骨折"])["scope_b"],
        ),
        ("old unspecified radius", not case("桡骨远端骨折", ["陈旧性桡骨骨折"])["scope_b"]),
        ("old unspecified humerus", not case("肱骨近端骨折", ["陈旧性肱骨骨折"])["scope_b"]),
        ("old unspecified femur", not case("股骨颈骨折", ["陈旧性股骨骨折"])["scope_b"]),
        ("old distinct femoral shaft", case("股骨颈骨折", ["陈旧性股骨干骨折"])["scope_a"]),
        (
            "older epiphysis ambiguity retained",
            case("桡骨远端骨骺分离", diagnosis_code="S52.500x003")["status"] == "信息不足",
        ),
        (
            "fusion OR re-fusion not definite revision",
            case("腰椎骨折", procedures=["2-3个椎骨融合或再融合"])["scope_a"],
        ),
        ("definite revision", not case("腰椎骨折", procedures=["腰椎再融合术"])["scope_b"]),
        ("hardware removal", not case("腰椎骨折", procedures=["椎骨内固定物取出术"])["scope_b"]),
        (
            "filter removal allowed",
            case("股骨颈骨折", procedures=["下腔静脉滤器取出术"])["scope_a"],
        ),
        ("bone malignancy", not case("胸椎骨折", ["椎体继发恶性肿瘤"])["scope_b"]),
        ("pathological etiology unresolved", not case("腰椎病理性骨折")["scope_b"]),
        ("cancer history not automatic exclusion", case("胸椎骨折", ["乳腺癌术后"])["scope_a"]),
        ("major associated injury", not case("腰椎骨折", ["肺挫伤"])["scope_b"]),
        ("multisite held separately", not case("腰椎骨折", ["股骨颈骨折"])["scope_b"]),
        (
            "non-specific femur duplication unproven",
            not case("股骨粗隆下骨折", ["股骨骨折"])["scope_b"],
        ),
        ("code conflict", not case("股骨颈骨折", diagnosis_code="S22.000")["scope_b"]),
        (
            "local lumbar code not pelvis",
            case("多发性腰椎骨折", diagnosis_code="S32.702")["scope_a"],
        ),
        ("blank operation is unknown", case("股骨颈骨折")["procedure"] == "手术栏未记录"),
        (
            "high energy retained in site-defined cohort",
            case("股骨颈骨折", injury_description="交通事故")["scope_b"],
        ),
        (
            "surface arthroplasty separated",
            model.procedure_group(["全髋关节表面置换术"], "髋部")[0] == "全髋表面置换",
        ),
        (
            "generic fixation not inferred plate",
            not model.procedure_group(["桡骨骨折切开复位内固定术"], "桡骨远端")[1],
        ),
        (
            "specific fixation overrides generic descriptor",
            model.procedure_group(
                ["桡骨骨折切开复位内固定术", "桡骨骨折切开复位钢板内固定术"], "桡骨远端"
            )[1],
        ),
        (
            "two specific implants unresolved",
            not model.procedure_group(
                ["桡骨骨折切开复位钢板内固定术", "桡骨骨折切开复位螺钉内固定术"], "桡骨远端"
            )[1],
        ),
        (
            "compound spine procedures separate",
            not model.procedure_group(
                ["经皮椎体球囊扩张成形术", "腰椎骨折切开复位内固定术"], "胸腰椎"
            )[1],
        ),
        (
            "vascular balloon not vertebral",
            not model.procedure_group(["冠状动脉球囊扩张成形术"], "胸腰椎")[1],
        ),
        (
            "no cross-operation spine fixation",
            not model.procedure_group(["椎骨活组织检查", "股骨骨折切开复位内固定术"], "胸腰椎")[1],
        ),
    ]
    for label, passed in tests:
        assert passed, label
    print(f"Passed {len(tests)} synthetic screening checks.")


if __name__ == "__main__":
    main()

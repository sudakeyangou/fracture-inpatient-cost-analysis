"""Read-only extraction of source XLS files; identifiers are replaced locally."""

from collections import Counter, defaultdict
from datetime import datetime
import csv
import hashlib
import hmac
import json
import math
import os

import xlrd

from paths import DATA, INTER, SOURCE_FILES


def clean(v):
    return str(v).strip() if v is not None else ""


def num(v):
    if v is None or v == "":
        return None
    try:
        value = float(v)
        return value if math.isfinite(value) else None
    except (ValueError, TypeError):
        return None


def write_csv(path, headers, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(headers)
        w.writerows(rows)


def main():
    INTER.mkdir(parents=True, exist_ok=True)
    salt_path = INTER / "local_linkage_key.bin"
    if not salt_path.exists():
        salt_path.write_bytes(os.urandom(32))
    salt = salt_path.read_bytes()
    records, manifest, footers = [], [], []
    vocabulary = defaultdict(lambda: Counter())
    pair_counts, procedure_counts = Counter(), Counter()
    reference_header = None
    seen_full, key_count, person_count = {}, Counter(), Counter()
    key_content = defaultdict(set)
    for filename in SOURCE_FILES:
        path = DATA / filename
        book = xlrd.open_workbook(str(path), on_demand=True)
        sheet = book.sheet_by_index(0)
        header = sheet.row_values(0)
        expected_positions = {
            0: "住院号",
            3: "性别",
            4: "年龄",
            11: "出院日期",
            14: "主要诊断编码",
            15: "主要诊断名称",
            39: "手术名称",
            56: "新首页总费用",
        }
        if len(header) != 57 or any(header[i] != label for i, label in expected_positions.items()):
            raise ValueError(f"Unexpected input schema: {filename}. See docs/input-schema.md.")
        if reference_header is None:
            reference_header = header
        assert header == reference_header, f"Header differs: {filename}"

        def get_date(row, col):
            cell = sheet.cell(row, col)
            if cell.value == "":
                return ""
            try:
                if cell.ctype == xlrd.XL_CELL_DATE:
                    return xlrd.xldate_as_datetime(cell.value, book.datemode).date().isoformat()
                return datetime.fromisoformat(str(cell.value)).date().isoformat()
            except (ValueError, TypeError):
                return ""

        file_records, date_counts = [], Counter()
        for r in range(1, sheet.nrows):
            values = sheet.row_values(r)
            # Aggregate footer is verified against the sum of encounter costs below.
            if not values[0] and not values[11] and not values[15]:
                footers.append(
                    {
                        "file": filename,
                        "row": r + 1,
                        "cost": num(values[56]),
                        "nonempty_columns": [header[c] for c, v in enumerate(values) if v != ""],
                    }
                )
                continue
            raw_id = clean(values[0])
            patient = (
                hmac.new(salt, raw_id.encode("utf-8"), hashlib.sha256).hexdigest()[:16]
                if raw_id
                else ""
            )
            discharge = get_date(r, 11)
            admission = num(values[1])
            visit_key = (
                f"{patient}|{admission}|{discharge}"
                if patient and discharge and admission is not None
                else ""
            )
            full_hash = hashlib.sha256(
                json.dumps(values, ensure_ascii=False).encode("utf-8")
            ).hexdigest()
            rid = f"{filename.removesuffix('.xls')}:{r + 1}"
            item = {
                "record_id": rid,
                "source_file": filename,
                "source_sheet": sheet.name,
                "source_row": r + 1,
                "patient_key": patient,
                "admission_count": admission,
                "visit_key": visit_key,
                "exact_duplicate_of": seen_full.get(full_hash, ""),
                "full_hash": full_hash,
                "sex": clean(values[3]),
                "age": num(values[4]),
                "discharge_date": discharge,
                "year": int(discharge[:4]) if discharge else None,
                "month": int(discharge[5:7]) if discharge else None,
                "admission_department": clean(values[10]),
                "discharge_department": clean(values[12]),
                "los": num(values[13]),
                "diagnosis_code": clean(values[14]),
                "main_diagnosis": clean(values[15]),
                "outcome": clean(values[17]),
                "other_diagnoses": [clean(v) for v in values[18:28] if clean(v)],
                "injury_code": clean(values[28]),
                "injury_description": clean(values[29]),
                "pathology": clean(values[31]),
                "surgery_date": get_date(r, 37),
                "procedure_code": clean(values[38]),
                "procedures": [clean(values[39])] if clean(values[39]) else [],
                "surgery_grade": clean(values[40]),
                "discharge_mode": clean(values[53]),
                "preop_los": num(values[55]),
                "cost": num(values[56]),
            }
            item["procedures"] += [clean(v) for v in values[44:53] if clean(v)]
            seen_full.setdefault(full_hash, rid)
            if visit_key:
                key_count[visit_key] += 1
                key_content[visit_key].add(full_hash)
            if patient:
                person_count[patient] += 1
            records.append(item)
            file_records.append(item)
            if discharge:
                date_counts[discharge[:7]] += 1
            yr = item["year"] or "日期缺失"
            for pos, label in [("主要", item["main_diagnosis"])] + [
                ("其他", d) for d in item["other_diagnoses"]
            ]:
                if label:
                    vocabulary[label][f"{pos}_{yr}"] += 1
            pair_counts[(item["diagnosis_code"], item["main_diagnosis"])] += 1
            procedure_counts.update(item["procedures"])
        total = round(sum(i["cost"] or 0 for i in file_records), 2)
        footer = [f for f in footers if f["file"] == filename]
        manifest.append(
            {
                "file": filename,
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "sheet": sheet.name,
                "header": header,
                "body_rows": sheet.nrows - 1,
                "encounter_rows": len(file_records),
                "footer_rows": len(footer),
                "sum_encounter_costs": total,
                "footer_costs": [f["cost"] for f in footer],
                "footer_reconciles": len(footer) == 1
                and footer[0]["cost"] is not None
                and abs(total - footer[0]["cost"]) < 0.011,
                "date_min": min(date_counts) if date_counts else "",
                "date_max": max(date_counts) if date_counts else "",
                "monthly_rows": dict(sorted(date_counts.items())),
                "missing": {
                    k: sum(i[k] is None or i[k] == "" or i[k] == [] for i in file_records)
                    for k in [
                        "age",
                        "sex",
                        "discharge_date",
                        "patient_key",
                        "diagnosis_code",
                        "main_diagnosis",
                        "procedures",
                        "cost",
                        "injury_description",
                    ]
                },
            }
        )
        book.release_resources()
    for i in records:
        i["visit_key_conflict"] = bool(i["visit_key"] and len(key_content[i["visit_key"]]) > 1)
        i["same_patient_rows"] = person_count.get(i["patient_key"], 0)
    with (INTER / "records.jsonl").open("w", encoding="utf-8") as f:
        for i in records:
            f.write(json.dumps(i, ensure_ascii=False) + "\n")
    (INTER / "source_manifest.json").write_text(
        json.dumps({"sources": manifest, "footers": footers}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    (INTER / "diagnosis_dictionary.json").write_text(
        json.dumps(
            [
                {"diagnosis": d, "n": sum(c.values()), "counts": dict(c)}
                for d, c in sorted(vocabulary.items(), key=lambda x: -sum(x[1].values()))
            ],
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    write_csv(
        INTER / "main_diagnosis_codes.csv",
        ["编码", "诊断", "记录数"],
        [(c, d, n) for (c, d), n in pair_counts.most_common()],
    )
    write_csv(
        INTER / "procedure_dictionary.csv", ["手术名称", "记录数"], procedure_counts.most_common()
    )
    summary = {
        "files": [
            {k: v for k, v in m.items() if k not in ["header", "monthly_rows", "sha256"]}
            for m in manifest
        ],
        "total_records": len(records),
        "exact_duplicates": sum(bool(i["exact_duplicate_of"]) for i in records),
        "conflicting_visit_rows": sum(i["visit_key_conflict"] for i in records),
        "patient_keys": len(person_count),
        "repeated_patient_keys": sum(n > 1 for n in person_count.values()),
        "sex_values": dict(Counter(i["sex"] for i in records)),
        "age_min": min(i["age"] for i in records if i["age"] is not None),
        "age_max": max(i["age"] for i in records if i["age"] is not None),
        "unique_diagnoses": len(vocabulary),
        "unique_procedures": len(procedure_counts),
    }
    (INTER / "profile_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

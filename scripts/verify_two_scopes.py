"""Reconcile screened encounters and independently recompute descriptive costs."""

from decimal import Decimal, ROUND_HALF_UP
import hashlib
import json

import xlrd

import screen_two_scopes as model
from paths import DATA, INTER


def main():
    manifest = json.loads((INTER / "source_manifest.json").read_text(encoding="utf-8"))
    for src in manifest["sources"]:
        assert hashlib.sha256((DATA / src["file"]).read_bytes()).hexdigest() == src["sha256"]
        assert src["footer_reconciles"]

    raw = {
        r["record_id"]: r for r in map(json.loads, (INTER / "records.jsonl").open(encoding="utf-8"))
    }
    allrows = [json.loads(x) for x in (INTER / "two_scope_records.jsonl").open(encoding="utf-8")]
    p = json.loads((INTER / "two_scope_payload.json").read_text(encoding="utf-8"))
    included = [r for r in allrows if r["scope_b"]]
    assert len(raw) == len(allrows) == sum(p["summary"]["status_counts"].values()) == 63050
    assert len({r["record_id"] for r in allrows}) == 63050
    assert len(included) == p["summary"]["scope_b_n"] == len(p["data"])
    assert len({r["record_id"] for r in p["data"]}) == len(included)
    assert {r["record_id"] for r in included} == {r["record_id"] for r in p["data"]}
    assert sum(r["scope_a"] for r in included) == p["summary"]["scope_a_n"]
    assert all(r["scope_b"] for r in allrows if r["scope_a"])
    assert all(r["age"] >= 50 and r["site"] in model.SITES and r["cost"] > 0 for r in included)
    assert all(r["month"] <= 10 for r in included if r["year"] == 2025)
    assert all(
        set(r["month"] for r in included if r["year"] == y) == set(range(1, 13))
        for y in range(2020, 2025)
    )
    assert all(
        not (
            set().union(
                *(
                    model.info(d)["sites"]
                    for d in [r["main_diagnosis"]] + r["other_diagnoses"]
                    if model.info(d)["active"]
                )
            )
            & {"颈椎"}
        )
        for r in included
    )
    for r in included:
        for k in [
            "age",
            "cost",
            "discharge_date",
            "main_diagnosis",
            "other_diagnoses",
            "procedures",
            "source_file",
            "source_row",
        ]:
            assert r[k] == raw[r["record_id"]][k], (r["record_id"], k)

    # Independent exact decimal interpolation (no model.describe or numpy).
    def rnd(x):
        return float(x.quantize(Decimal(".01"), rounding=ROUND_HALF_UP))

    def quantile(values, q):
        pos = (len(values) - 1) * q
        lower = int(pos)
        fraction = pos - lower
        return values[lower] * (1 - fraction) + values[min(lower + 1, len(values) - 1)] * fraction

    def check(d, rows):
        assert len(rows) == d["n"]
        if not rows:
            assert all(d[k] is None for k in ["mean", "median", "p25", "p75", "start", "end"])
            return
        vals = sorted(Decimal(str(r["cost"])) for r in rows)
        expected = [
            rnd(sum(vals) / len(vals)),
            rnd(quantile(vals, Decimal(".5"))),
            rnd(quantile(vals, Decimal(".25"))),
            rnd(quantile(vals, Decimal(".75"))),
        ]
        assert expected == [d[k] for k in ["mean", "median", "p25", "p75"]], (d, expected)
        assert {x["record_id"] for x in p["data"][d["start"] : d["end"] + 1]} == {
            x["record_id"] for x in rows
        }

    for d in p["overall"]:
        check(
            d,
            [
                r
                for r in included
                if r["year"] == d["year"] and (d["scope"] == model.SCOPE_B or r["scope_a"])
            ],
        )
    for d in p["surgery"]:
        check(
            d,
            [
                r
                for r in included
                if r["year"] == d["year"]
                and r["site"] == d["site"]
                and r["procedure"] == d["procedure"]
                and r["procedure_comparable"]
            ],
        )
    assert (
        sum(d["n"] for d in p["surgery"])
        == sum(r["procedure_comparable"] for r in included)
        == p["summary"]["surgery_comparable_n"]
    )
    assert sum(d["n"] for d in p["coverage"]) == len(included)

    # Read all included source rows directly from the original XLS, never write XLS.
    books = {name: xlrd.open_workbook(str(DATA / name)) for name in p["sources"]}
    for r in included:
        b = books[r["source_file"]]
        sh = b.sheet_by_name(r["source_sheet"])
        i = r["source_row"] - 1
        assert abs(float(sh.cell_value(i, 56)) - r["cost"]) < 0.00001
        assert str(sh.cell_value(i, 15)).strip() == r["main_diagnosis"]
        assert float(str(sh.cell_value(i, 4)).replace("岁", "").strip()) == r["age"]
        # All source operation columns and other diagnoses are checked as lists.
        ops = [
            str(sh.cell_value(i, j)).strip()
            for j in [39] + list(range(44, 53))
            if str(sh.cell_value(i, j)).strip()
        ]
        assert ops == r["procedures"], r["record_id"]

    result = {
        "source_hashes_unchanged": True,
        "source_row_cost_diagnosis_age_procedures_checked": len(included),
        "unique_encounters": len(included),
        "scope_a_n": p["summary"]["scope_a_n"],
        "scope_b_n": p["summary"]["scope_b_n"],
        "overall_rows_recomputed": len(p["overall"]),
        "surgery_rows_recomputed": len(p["surgery"]),
        "surgery_comparable_n": p["summary"]["surgery_comparable_n"],
        "all_available_months": True,
    }
    for book in books.values():
        book.release_resources()
    (INTER / "two_scope_verification.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()

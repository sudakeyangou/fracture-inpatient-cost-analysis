# Original study inputs

The local runner reads the first worksheet of each legacy Excel `.xls` file. It expects the 57-column layout in the same order in all three files. The first row has field names. The source reconciliation checks one aggregate footer per file against the sum of the encounter rows.

| Expected file | Discharge period |
| --- | --- |
| `20-21.xls` | January 2020–December 2021 |
| `22-23.xls` | January 2022–December 2023 |
| `24-25.10.xls` | January 2024–October 2025 |

| Excel column number (1-based) | Fields used in the analysis |
| --- | --- |
| 1–2 | Hospital encounter identifier field (`住院号`) and admission sequence (`住院次数`), used locally for record checks |
| 4–5 | Sex (`性别`, 1 = male and 2 = female) and age in years (`年龄`) |
| 11–14 | Admission department, discharge date (`出院日期`), discharge department, and length of stay |
| 15–16 | Primary diagnosis code (`主要诊断编码`) and diagnosis text (`主要诊断名称`) |
| 18–30 | Discharge outcome description, up to ten secondary diagnoses, injury cause code and text |
| 32 | Pathology diagnosis |
| 38–41 | First procedure date, code, name (`手术名称`), and grade |
| 45–53 | Additional procedure names |
| 54, 56 | Discharge mode and preoperative length of stay |
| 57 | Final inpatient total cost (`新首页总费用`), nominal CNY |

Extraction reads the workbooks without modifying them. The local outputs include pseudonymized linkage and audit fields. Free-text diagnoses and injury descriptions can still contain sensitive information. Both source and all generated artifacts stay within the authorized environment.

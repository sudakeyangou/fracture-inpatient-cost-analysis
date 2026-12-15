# 2020—2025 年骨折住院总费用研究代码

[英文说明](README.md) · [分析方法](docs/methods.md) · [输入字段](docs/input-schema.md)

本研究以住院例次为单位，纳入 50 岁及以上的目标部位骨折。A 范围为胸腰椎和髋部，B 范围在 A 的基础上增加桡骨远端、肱骨近端及骨盆／骶骨。颈椎骨折排除在两个范围之外。纳入无需诊断中写明骨质疏松。结局为每次住院最终总费用，单位为人民币元，包含各支付方承担的费用。2020—2024 年使用全年数据，2025 年使用 1—10 月。

审稿人可通过[代码索引](README.md#for-reviewers)查看各步骤，或直接查看[筛选规则](scripts/screen_two_scopes.py)、[基线统计](scripts/profile_baseline.py)和[费用模型](scripts/fit_adjusted_costs.py)。费用比较包括所有纳入例次的总体分析、同部位同术式比较和敏感性分析。

使用 Python 3.12，激活 Python 虚拟环境后，在本目录运行以下命令即可检查合成样例。

```sh
python -m pip install -r requirements.txt
python run_analysis.py --check
```

持有授权原始数据时，可按[字段说明](docs/input-schema.md)准备输入并复跑。

```sh
python run_analysis.py --data-dir "<原始表目录>" --run-dir "<独立空目录>"
```

添加 `--figures` 可生成总体费用曲线和同术式费用比较图。原始表和逐例运行产物由医院另行保管。复跑结果包含敏感记录，应保存于代码仓库之外的授权位置。

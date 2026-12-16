# 2020—2025 年骨折住院总费用研究代码

[英文说明](README.md) · [分析方法](docs/methods.md) · [输入字段](docs/input-schema.md)

本研究以住院例次为单位，纳入 50 岁及以上的目标部位骨折。A 范围为胸腰椎和髋部，B 范围在 A 的基础上增加桡骨远端、肱骨近端及骨盆／骶骨。颈椎骨折排除在两个范围之外。纳入无需诊断中写明骨质疏松。结局为每次住院最终总费用，单位为人民币元，包含各支付方承担的费用。2020—2024 年使用全年数据，2025 年使用 1—10 月。

原年度结果和同术式比较使用 2020—2024 年全年、2025 年 1—10 月。返修增加了每年均取 1—10 月的总体费用比较，分别报告名义费用和按全国居民消费价格指数折算到 2020 年同期价格的费用。返修稿摘要引用 A 范围的同期名义费用结果。两种同期模型仍以本范围原分析的全部纳入病例为标准化参考人群。

审稿人可直接查看[筛选规则](scripts/screen_two_scopes.py)、[基线统计](scripts/profile_baseline.py)、[原费用模型](scripts/fit_adjusted_costs.py)和[返修补充分析](scripts/revision_checks.py)。

使用 Python 3.12，激活 Python 虚拟环境后，在本目录运行以下命令即可检查合成样例。

```sh
python -m pip install -r requirements.txt
python run_analysis.py --check
```

持有授权原始数据时，可按[字段说明](docs/input-schema.md)准备输入并复跑。

```sh
python run_analysis.py --data-dir "<原始表目录>" --run-dir "<独立空目录>"
```

返修各表写入 `results/revision/`，包括同期及 CPI 费用比较（R4）、逐年记录完整性（R5）和逐年病例筛选流向（R6）。在 Python 跑完后，可用以下命令独立复核表 R5 和表 S7 的两项模型，并生成返修稿英文图 7。

```sh
Rscript scripts/verify_revision.R "<运行结果目录>"
Rscript scripts/plot_revision_figure.R "<运行结果目录>"
```

复核使用 R 自带的包。图 7 需要 `ggplot2`、`patchwork`、`scales` 和 `ragg`，导出 PDF 需要 Cairo 支持。Python 命令添加 `--figures` 可生成原中文费用图。原始表和运行结果应保存于代码仓库之外的授权位置。

"""Plot crude and standardized annual costs and the procedure endpoint contrasts."""

from pathlib import Path
import os
import json
from paths import INTER, RESULTS

OUT = RESULTS / "adjusted"
os.environ.setdefault("MPLCONFIGDIR", str(INTER / "matplotlib_config"))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ticker
import numpy as np

SHORT = {
    "P1": "胸腰椎：球囊／后凸成形",
    "P2": "胸腰椎：切开复位内固定\n（未记融合／减压）",
    "P3": "髋部：闭合复位髓内钉",
    "P4": "髋部：全髋置换",
    "P5": "髋部：股骨头／半髋置换",
    "P6": "髋部：闭合复位螺钉",
    "P7": "髋部：切开复位髓内钉",
    "P8": "桡骨远端：切开复位钢板",
    "P9": "肱骨近端：切开复位钢板",
}


def chinese_font():
    explicit = os.environ.get("FRACTURE_PLOT_FONT")
    if explicit:
        font = Path(explicit)
        if not font.is_file():
            raise FileNotFoundError("FRACTURE_PLOT_FONT must point to a readable CJK font file.")
        font_manager.fontManager.addfont(str(font))
        return font_manager.FontProperties(fname=str(font)).get_name()
    installed = {font.name for font in font_manager.fontManager.ttflist}
    for candidate in ("Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC", "Source Han Sans SC"):
        if candidate in installed:
            return candidate
    raise RuntimeError(
        "Install a Simplified Chinese font or set FRACTURE_PLOT_FONT to its file path."
    )


def plots(p):
    family = chinese_font()
    plt.rcParams.update(
        {
            "font.family": family,
            "font.size": 10,
            "axes.unicode_minus": False,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), sharey=True)
    for ax, m in zip(axes, p["main_models"][:2]):
        rows = m["annual"]
        x = np.arange(6)
        y = np.array([r["adjusted_mean"] for r in rows]) / 10000
        lo = np.array([r["mean_ci_low"] for r in rows]) / 10000
        hi = np.array([r["mean_ci_high"] for r in rows]) / 10000
        raw = np.array([r["crude_mean"] for r in rows]) / 10000
        ax.plot(x, raw, "o--", color="#8A939C", lw=1.5, ms=4, label="原始均值")
        ax.fill_between(x, lo, hi, color="#2E6185", alpha=0.16, label="调整均值95%置信区间")
        ax.plot(x, y, "o-", color="#254F70", lw=2, ms=4, label="调整均值")
        ax.set_xticks(x, ["2020", "2021", "2022", "2023", "2024", "2025\n1—10月"])
        ax.set_ylim(0, 6)
        ax.set_xlim(-0.2, 5.2)
        ax.yaxis.set_major_locator(ticker.MultipleLocator(1))
        ax.grid(axis="y", alpha=0.2)
        ax.set_axisbelow(True)
        ax.set_title(
            "A 胸腰椎＋髋部" if m["scope"] == "A" else "B 扩展常见部位",
            loc="left",
            fontsize=12,
            pad=12,
        )
        ax.text(
            0.02,
            0.06,
            f"2025年相对2020年：下降{-m['endpoint']['change_vs_2020']:.1%}",
            transform=ax.transAxes,
            color="#254F70",
        )
    axes[0].set_ylabel("每次住院总费用（万元）")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels, ncol=3, loc="upper center", bbox_to_anchor=(0.52, 0.98), frameon=False
    )
    fig.subplots_adjust(left=0.08, right=0.985, top=0.82, bottom=0.2, wspace=0.14)
    fig.text(
        0.08,
        0.045,
        "2020—2024年全年，2025年1—10月。调整年龄、性别、部位，允许各部位年度变化不同。",
        fontsize=9,
        color="#515D68",
    )
    fig.savefig(OUT / "总体费用变化.png", dpi=180)
    fig.savefig(OUT / "总体费用变化.pdf")
    plt.close(fig)
    models = p["main_models"][2:]
    fig, ax = plt.subplots(figsize=(10.5, 6.8))
    ys = np.arange(len(models))[::-1]
    for y, m in zip(ys, models):
        e = m["endpoint"]
        center = e["change_vs_2020"] * 100
        lo = (e["ratio_ci_low"] - 1) * 100
        hi = (e["ratio_ci_high"] - 1) * 100
        ax.errorbar(
            center,
            y,
            xerr=[[center - lo], [hi - center]],
            fmt="o",
            color="#254F70",
            capsize=3,
            ms=5,
        )
        ax.text(4, y, f"{center:.1f}%  [{lo:.1f}%, {hi:.1f}%]", va="center", fontsize=9)
    ax.axvline(0, color="#9A6262", lw=1, ls="--")
    ax.set_yticks(ys, [SHORT[m["model_id"]] for m in models])
    ax.set_xlim(-60, 3)
    ax.set_ylim(-0.7, len(models) - 0.3)
    ax.set_xlabel("2025年相对2020年的调整后费用变化（%）")
    ax.grid(axis="x", alpha=0.18)
    ax.set_axisbelow(True)
    ax.set_title("同部位、明确术式内的费用变化", loc="left", fontsize=13, pad=16)
    ax.text(4, len(models) - 0.05, "变化及95%置信区间", fontsize=9, va="bottom")
    fig.subplots_adjust(left=0.33, right=0.74, top=0.88, bottom=0.16)
    fig.text(
        0.04,
        0.035,
        "2025年为1—10月。各组调整年龄、性别和可用亚型；切开复位髓内钉组主模型仅调整年龄、性别。\n仅代表术式记录明确的病例；桡骨远端、肱骨近端近年的可分类覆盖率较低。",
        fontsize=9,
        color="#515D68",
    )
    fig.savefig(OUT / "同术式费用变化.png", dpi=180)
    fig.savefig(OUT / "同术式费用变化.pdf")
    plt.close(fig)


def main():
    payload = json.loads((INTER / "adjusted_cost_payload.json").read_text(encoding="utf-8"))
    plots(payload)


if __name__ == "__main__":
    main()

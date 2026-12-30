# -*- coding: utf-8 -*-
"""从分析输出重新绘制三幅图，同时保存 SVG 矢量图和 300 dpi PNG 预览。

输入：results/pca_coordinates.csv（spark_analysis.py 输出）
      results/feature_importance_Butyric_acid_mM.csv 等（spark_analysis.py 输出）
      outputs/rule_based_verdicts.json（rule_score.py 输出）
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap, BoundaryNorm
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CAPS = ["lactose_utilization", "lactate_production", "lactate_utilization", "ethanol_production",
        "acetate_production", "butyrate_production", "caproate_chain_elongation", "succinate_production"]
CAP_CN = ["乳糖利用", "乳酸产生", "乳酸利用", "乙醇产生", "乙酸产生", "丁酸产生", "链延伸产己酸", "琥珀酸产生"]
MAGS = ["ACID1", "ACT2", "ATO3", "ATO6", "BIF2", "BIF11", "BIF18", "CLOS1", "LCO1", "SPH2"]


def main():
    parser = argparse.ArgumentParser(description="绘制 UFMP 论文图件")
    parser.add_argument("--figure-dir", default=str(ROOT / "figures_regenerated"))
    args = parser.parse_args()
    figdir = Path(args.figure_dir)
    figdir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": ["Noto Sans CJK JP", "Microsoft YaHei", "SimHei", "DejaVu Sans"],
                         "svg.fonttype": "path", "font.size": 10.5})

    # 图 1：PCA 样本分布。特征向量符号具有任意性，采用与论文一致的确定性方向约定。
    pca = pd.read_csv(ROOT / "results" / "pca_coordinates.csv")
    pca.columns = [c.lstrip("﻿") for c in pca.columns]
    if np.corrcoef(pca["day"], pca["PC1"])[0, 1] > 0:
        pca["PC1"] = -pca["PC1"]
    if pca.loc[pca["day"] == 0, "PC2"].iloc[0] > pca["PC2"].mean():
        pca["PC2"] = -pca["PC2"]
    periods = list("ABCDE")
    colors = dict(zip(periods, ["#4C78A8", "#F58518", "#54A24B", "#B279A2", "#E45756"]))
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    for period in periods:
        g = pca[pca["period"] == period]
        ax.scatter(g["PC1"], g["PC2"], s=58, color=colors[period], edgecolor="white", linewidth=0.6,
                   label=f"阶段 {period}", zorder=3)
    for _, r in pca.iterrows():
        ax.annotate(str(int(r["day"])), (r["PC1"], r["PC2"]), xytext=(4, 4),
                    textcoords="offset points", fontsize=7.5, color="#444444")
    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")
    ax.axhline(0, color="#cccccc", lw=0.7, zorder=0)
    ax.axvline(0, color="#cccccc", lw=0.7, zorder=0)
    ax.legend(frameon=False, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.14))
    fig.tight_layout()
    fig.savefig(figdir / "图1_PCA样本分布.svg")
    fig.savefig(figdir / "图1_PCA样本分布.png", dpi=300)
    plt.close(fig)

    # 图 2：丁酸和琥珀酸的随机森林重要性（各取前六位）。
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.4))
    for ax, target, title, color in [
        (axes[0], "Butyric_acid_mM", "丁酸", "#4C78A8"),
        (axes[1], "Succinic_acid_mM", "琥珀酸", "#F58518")]:
        g = pd.read_csv(ROOT / "results" / f"feature_importance_{target}.csv")
        g.columns = [c.lstrip("﻿") for c in g.columns]
        g = g.head(6).sort_values("importance")
        ax.barh(g["MAG"], g["importance"], color=color)
        ax.set_title(title)
        ax.set_xlabel("随机森林特征重要性")
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(figdir / "图2_随机森林特征重要性.svg")
    fig.savefig(figdir / "图2_随机森林特征重要性.png", dpi=300)
    plt.close(fig)

    # 图 3：基因证据判定矩阵。
    res = json.loads((ROOT / "outputs" / "rule_based_verdicts.json").read_text(encoding="utf-8"))
    value = {"支持": 1.0, "部分支持": 0.5, "不支持": 0.0}
    matrix = np.array([[value[res[m][c]["verdict"]] for c in CAPS] for m in MAGS])
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    cmap = ListedColormap(["#d9d9d9", "#f4c07a", "#3d9e46"])
    norm = BoundaryNorm([-0.25, 0.25, 0.75, 1.25], cmap.N)
    ax.imshow(matrix, cmap=cmap, norm=norm, aspect="auto")
    symbol = {1.0: "●", 0.5: "◐", 0.0: "○"}
    for i in range(len(MAGS)):
        for j in range(len(CAPS)):
            ax.text(j, i, symbol[matrix[i, j]], ha="center", va="center", fontsize=13,
                    color="white" if matrix[i, j] == 1.0 else "#555555")
    ax.set_xticks(range(len(CAPS)), CAP_CN, rotation=35, ha="right")
    ax.set_yticks(range(len(MAGS)), MAGS)
    ax.set_xticks(np.arange(-0.5, len(CAPS)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(MAGS)), minor=True)
    ax.grid(which="minor", color="white", lw=1.6)
    ax.tick_params(which="both", length=0)
    for spine in ax.spines.values(): spine.set_visible(False)
    ax.legend(handles=[mpatches.Patch(color="#3d9e46", label="支持"),
                       mpatches.Patch(color="#f4c07a", label="部分支持"),
                       mpatches.Patch(color="#d9d9d9", label="不支持")],
              loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3, frameon=False)
    fig.tight_layout()
    fig.savefig(figdir / "图3_基因证据功能判定矩阵.svg")
    fig.savefig(figdir / "图3_基因证据功能判定矩阵.png", dpi=300)
    plt.close(fig)
    print("三幅 SVG/PNG 图已保存至", figdir)


if __name__ == "__main__":
    main()

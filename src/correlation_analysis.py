# -*- coding: utf-8 -*-
"""菌群—产物相关分析与阶段汇总（pandas，配合 spark_analysis.py 使用）。

用法：python src/correlation_analysis.py
输出：outputs/mag_product_pearson_correlation.csv
      outputs/period_product_means.csv
      outputs/period_top5_mag.csv
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "analysis_table.csv"
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)

df = pd.read_csv(DATA)
META = ["sample", "day", "period"]
METAB = [c for c in df.columns if c.endswith("_mM")]
OTHER = [c for c in df.columns if ("COD" in c) or ("suspended_solids" in c) or c.endswith("_g/L")]
MAG = [c for c in df.columns if c not in META + METAB + OTHER]
print(f"样本数: {len(df)}  MAG 特征数: {len(MAG)}  产物指标: {len(METAB)}")

# 217 × 14 Pearson 相关矩阵
corr = df[MAG + METAB].corr().loc[MAG, METAB]
corr.to_csv(OUT / "mag_product_pearson_correlation.csv")

# 各阶段产物平均浓度
df.groupby("period")[METAB].mean().to_csv(OUT / "period_product_means.csv")

# 各阶段平均丰度前五位 MAG
rows = []
for period, group in df.groupby("period"):
    means = group[MAG].mean().sort_values(ascending=False)
    for rank, (mag, value) in enumerate(means.head(5).items(), 1):
        rows.append({"period": period, "rank": rank, "mag": mag,
                     "mean_relative_abundance": float(value)})
pd.DataFrame(rows).to_csv(OUT / "period_top5_mag.csv", index=False)
print("DONE ->", OUT)

# -*- coding: utf-8 -*-
"""
阶段3：基于 PySpark 的拓展分析
论文：Walters et al. (2023)  UFMP 乳清渗透液发酵宏菌群
输入：data/analysis_table.csv（20 样本 × 217 MAG 丰度 + 产物浓度 + 阶段标签）
输出：results/ 下 PCA 坐标、聚类标签、阶段-聚类对照、随机森林特征重要性

运行方式（虚拟机 Ubuntu，Spark 3.4.0）：
    spark-submit spark_analysis.py
或：
    pyspark spark_analysis.py
"""
import os
import csv
from pyspark.sql import SparkSession
from pyspark.ml.feature import VectorAssembler, StandardScaler, PCA
from pyspark.ml.clustering import KMeans, BisectingKMeans
from pyspark.ml.regression import RandomForestRegressor
from pyspark.ml.evaluation import ClusteringEvaluator

# ---------------- 路径配置 ----------------
BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data", "analysis_table.csv")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

# ---------------- 建立 Spark 会话（本地模式） ----------------
# 覆盖 Hadoop 默认 FS 为本地文件系统，避免继承 core-site.xml 的 hdfs:// 去连未启动的 NameNode
spark = (
    SparkSession.builder
    .appName("UFMP-Fermentation-Reanalysis")
    .master("local[*]")
    .config("spark.hadoop.fs.defaultFS", "file:///")
    .getOrCreate()
)
spark.sparkContext.setLogLevel("WARN")

# ---------------- 读取数据 ----------------
df = spark.read.option("header", True).option("inferSchema", True).csv("file://" + DATA)
# 去掉首列可能带的 BOM
first_col = df.columns[0]
df = df.withColumnRenamed(first_col, first_col.lstrip("\ufeff"))

META = ["sample", "day", "period"]
METAB = [c for c in df.columns if c.endswith("_mM")]
# 非菌种、非产物的工程指标列：总/可溶性 COD、挥发性悬浮固体
OTHER = [c for c in df.columns if ("COD" in c) or ("suspended_solids" in c) or c.endswith("_g/L")]
MAG = [c for c in df.columns if c not in META + METAB + OTHER]

print(f"样本数: {df.count()}  MAG 特征数: {len(MAG)}  产物指标: {len(METAB)}")

df = df.fillna(0.0)

# ---------------- 特征组装 + 标准化 ----------------
assembler = VectorAssembler(inputCols=MAG, outputCol="features_raw")
df_vec = assembler.transform(df)

scaler = StandardScaler(inputCol="features_raw", outputCol="features")
scaler_model = scaler.fit(df_vec)
df_vec = scaler_model.transform(df_vec)

# ---------------- PCA 降维 ----------------
pca = PCA(k=5, inputCol="features", outputCol="pca")
pca_model = pca.fit(df_vec)
df_pca = pca_model.transform(df_vec)

explained = pca_model.explainedVariance
print("PCA 各主成分解释方差:", [round(float(x), 4) for x in explained])

# 收集 PCA 坐标
pca_rows = df_pca.select("sample", "day", "period", "pca").collect()
with open(os.path.join(OUT, "pca_coordinates.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["sample", "day", "period", "PC1", "PC2", "PC3", "PC4", "PC5"])
    for r in pca_rows:
        vec = r["pca"]
        w.writerow([r["sample"], r["day"], r["period"]] + [round(float(x), 5) for x in vec])

# ---------------- K-Means 聚类（k=5，对应原文 A-E 五阶段） ----------------
km = KMeans(k=5, seed=42, featuresCol="features")
km_model = km.fit(df_vec)
df_km = km_model.transform(df_vec).withColumnRenamed("prediction", "km_pred")

# 二分 K-Means 作为稳定性对照
bkm = BisectingKMeans(k=5, seed=42, featuresCol="features")
bkm_model = bkm.fit(df_vec)
df_km = bkm_model.transform(df_km).withColumnRenamed("prediction", "bkm_pred")

# 轮廓系数（聚类紧凑度/分离度）
evaluator = ClusteringEvaluator(featuresCol="features", predictionCol="km_pred", metricName="silhouette")
silhouette = evaluator.evaluate(df_km)
print(f"K-Means 轮廓系数: {silhouette:.4f}")

# 聚类标签落盘
label_rows = df_km.select("sample", "day", "period", "km_pred", "bkm_pred").collect()
with open(os.path.join(OUT, "kmeans_labels.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["sample", "day", "period", "km_pred", "bkm_pred"])
    for r in label_rows:
        w.writerow([r["sample"], r["day"], r["period"], r["km_pred"], r["bkm_pred"]])

# 阶段标签 × K-Means 预测 混淆对照
crosstab = df_km.crosstab("period", "km_pred").orderBy("period_km_pred")
ct_rows = crosstab.collect()
header = ct_rows[0].__fields__ if hasattr(ct_rows[0], "__fields__") else crosstab.columns
with open(os.path.join(OUT, "cluster_period_crosstab.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(header)
    for r in ct_rows:
        w.writerow(list(r))

# ---------------- 随机森林：MAG 丰度 -> 产物浓度，筛选关键 MAG ----------------
TARGETS = [
    "Ethanol_mM", "Lactic_acid_mM", "Succinic_acid_mM", "Acetic_acid_mM",
    "Butyric_acid_mM", "Hexanoic_acid_mM", "Octanoic_acid_mM",
]
summary_lines = [
    f"样本数: {df.count()}",
    f"MAG 特征数: {len(MAG)}",
    f"PCA 解释方差: {[round(float(x), 4) for x in explained]}",
    f"K-Means 轮廓系数: {round(silhouette, 4)}",
]

for target in TARGETS:
    if target not in df_vec.columns:
        continue
    rf = RandomForestRegressor(
        featuresCol="features", labelCol=target, numTrees=50, seed=42
    )
    rf_model = rf.fit(df_vec)
    importance = rf_model.featureImportances
    ranked = sorted(zip(MAG, importance), key=lambda x: -x[1])
    top = ranked[:10]
    with open(os.path.join(OUT, f"feature_importance_{target}.csv"), "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["MAG", "importance"])
        for mag, imp in top:
            w.writerow([mag, round(float(imp), 5)])
    summary_lines.append(
        f"{target}  top3 MAG: " + ", ".join(f"{m}({round(float(i),3)})" for m, i in top[:3])
    )
    print(f"{target}  top3: ", [(m, round(float(i), 3)) for m, i in top[:3]])

with open(os.path.join(OUT, "run_summary.txt"), "w", encoding="utf-8-sig") as f:
    f.write("\n".join(summary_lines))

spark.stop()
print("DONE ->", OUT)

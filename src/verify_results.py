# -*- coding: utf-8 -*-
"""自动核对本次运行与论文报告的关键结果，生成 outputs/verification_report.json。

核对来源：
- results/run_summary.txt（spark_analysis.py 输出）：PCA 解释方差、K-Means 轮廓系数
- results/feature_importance_*.csv（spark_analysis.py 输出）：随机森林首位 MAG 与重要性
- outputs/mag_product_pearson_correlation.csv（correlation_analysis.py 输出）：关键相关系数
- outputs/rule_based_verdicts.json（rule_score.py 输出）：基因证据判定
"""
import json
import re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def close(actual, expected, tolerance):
    return abs(float(actual) - expected) <= tolerance


def main():
    checks = []

    # ---- PCA 解释方差与聚类轮廓系数：从 run_summary.txt 解析 ----
    summary_text = (ROOT / "results" / "run_summary.txt").read_text(encoding="utf-8-sig")
    m = re.search(r"PCA 解释方差:\s*\[([^\]]+)\]", summary_text)
    if m is None:
        m = re.search(r"PCA[^\n]*\[([^\]]+)\]", summary_text)
    actual_pca = [float(x) for x in m.group(1).split(",")]
    expected_pca = [0.187, 0.153, 0.123, 0.107, 0.080]
    for i, (actual, expected) in enumerate(zip(actual_pca, expected_pca), 1):
        checks.append({"item": f"PC{i} 解释方差", "actual": actual, "expected": expected,
                       "tolerance": 0.003, "pass": close(actual, expected, 0.003)})
    m = re.search(r"轮廓系数[:\s]+([0-9.]+)", summary_text)
    sil = float(m.group(1))
    checks.append({"item": "K-Means 轮廓系数", "actual": sil, "expected": 0.170,
                   "tolerance": 0.020, "pass": close(sil, 0.170, 0.020),
                   "note": "聚类标签可置换；不同 Spark 版本允许小幅差异"})

    # ---- 随机森林：丁酸、琥珀酸的首位 MAG 与重要性 ----
    for target, mag, expected in [("Butyric_acid_mM", "CLOS1", 0.225),
                                  ("Succinic_acid_mM", "ACT2", 0.154)]:
        g = pd.read_csv(ROOT / "results" / f"feature_importance_{target}.csv")
        g.columns = [c.lstrip("﻿") for c in g.columns]
        first = g.iloc[0]
        checks.append({"item": f"{target} 随机森林首位及重要性",
                       "actual": {"first": first["MAG"], "importance": float(first["importance"])},
                       "expected": {"first": mag, "importance": expected}, "tolerance": 0.020,
                       "pass": first["MAG"] == mag and close(first["importance"], expected, 0.020),
                       "note": "固定随机种子 42；不同 Spark 版本允许小幅差异"})

    # ---- 关键 Pearson 相关系数 ----
    corr = pd.read_csv(ROOT / "outputs" / "mag_product_pearson_correlation.csv", index_col=0)
    for mag, product, expected in [("ACT2", "Succinic_acid_mM", 0.93),
                                   ("CLOS1", "Butyric_acid_mM", 0.89),
                                   ("SPH2", "Ethanol_mM", 0.10),
                                   ("SPH2", "Hexanoic_acid_mM", 0.54)]:
        actual = float(corr.loc[mag, product])
        checks.append({"item": f"{mag}—{product} Pearson r", "actual": actual,
                       "expected": expected, "tolerance": 0.005, "pass": close(actual, expected, 0.005)})

    # ---- 基因证据判定：与参考结果完全一致 ----
    actual_rules = json.loads((ROOT / "outputs" / "rule_based_verdicts.json").read_text(encoding="utf-8"))
    expected_rules = json.loads((ROOT / "reference_outputs" / "rule_based_verdicts.json").read_text(encoding="utf-8"))
    checks.append({"item": "80 项基因证据判定及支持基因", "pass": actual_rules == expected_rules,
                   "expected": "与 reference_outputs/rule_based_verdicts.json 完全一致"})

    report = {"all_passed": all(c["pass"] for c in checks), "checks": checks}
    out = ROOT / "outputs"
    out.mkdir(exist_ok=True)
    (out / "verification_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                                  encoding="utf-8")
    for c in checks:
        print(("PASS" if c["pass"] else "FAIL"), c["item"], "| 实际:", c.get("actual"),
              "| 预期:", c["expected"])
    print("总体结果：", "PASS" if report["all_passed"] else "FAIL")
    if not report["all_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

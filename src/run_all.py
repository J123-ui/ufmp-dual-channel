# -*- coding: utf-8 -*-
"""在仓库根目录依次执行全部复现步骤：python src/run_all.py"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STEPS = [
    ("规则化基因证据评分", "src/rule_score.py"),
    ("菌群—产物相关分析与阶段汇总", "src/correlation_analysis.py"),
    ("Spark 统计分析（PCA / K-Means / 随机森林）", "spark_analysis.py"),
    ("矢量图绘制", "src/make_figures.py"),
    ("结果自动核对", "src/verify_results.py"),
]

for name, script in STEPS:
    print("\n===", name, "===", flush=True)
    subprocess.run([sys.executable, script], cwd=ROOT, check=True)
print("\n全部步骤完成。Spark 结果位于 results/，其余结果位于 outputs/，"
      "自动核对报告为 outputs/verification_report.json。")

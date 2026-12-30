# UFMP 发酵群落的双通道功能推断

本仓库配套论文《基于统计学习与基因证据的乳清渗透液发酵菌群功能推断》，提供数据、分析代码、参考结果和矢量图，用于复现论文中的统计分析、基因证据评分及图件。

## 1. 研究内容

分析对象为 Walters 等（2023）公开的超滤乳清渗透液（UFMP）长期厌氧发酵数据，包括 20 个样本、217 个非冗余宏基因组组装基因组（MAG）的相对丰度及同步产物浓度。

分析包括：

1. 基于 PySpark 的标准化、PCA、K-Means、二分 K-Means 和随机森林回归；
2. 菌群—产物 Pearson 相关分析与阶段产物谱汇总（pandas）；
3. 基于 JGI 基因注释和预定义途径规则的 10 个优势 MAG × 8 项代谢能力评分；
4. 三幅论文图件的 SVG 矢量输出；
5. 关键结果的自动核对。

## 2. 数据出处

- Walters K A, et al. *Frontiers in Bioengineering and Biotechnology*, 2023, 11: 1173656. DOI: [10.3389/fbioe.2023.1173656](https://doi.org/10.3389/fbioe.2023.1173656)
- 原始测序数据：NCBI BioProject [PRJNA768492](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA768492)
- JGI 基因注释：原文配套仓库 [GLBRC/UFMP-metagenomics](https://github.com/GLBRC/UFMP-metagenomics)
- `data/` 中的 CSV 为从原文补充材料 Table 1 的 S1、S5、S6 和 S7 子表整理得到的分析数据；`mag_products.json` 为从 10 个优势 MAG 的 gff 注释提取的基因产物清单。

## 3. 仓库结构

```text
ufmp-dual-channel/
├── data/                         # 分析宽表、样本信息、产物浓度与基因产物清单
├── spark_analysis.py             # Spark 统计分析：PCA、K-Means、随机森林（作者原始脚本）
├── src/
│   ├── clean_data.py             # 从 Table 1.XLSX 重新预处理（可选）
│   ├── correlation_analysis.py   # 菌群—产物相关分析与阶段汇总（pandas）
│   ├── rule_score.py             # 规则化基因证据评分
│   ├── make_figures.py           # 三幅图的 SVG/PNG 输出
│   ├── verify_results.py         # 自动核对关键结果
│   └── run_all.py                # 一键运行全部步骤
├── reference_outputs/            # 论文分析所用的参考判定结果
├── figures/                      # 论文三幅图的 SVG 矢量源文件
├── outputs/                      # 运行后生成，首次运行前可为空
├── 论文_矢量图版.docx            # 内嵌 EMF 矢量图的论文版本
└── requirements.txt              # Python 依赖
```

## 4. 一键复现

### 环境要求

- 64 位 Linux、macOS 或 Windows；
- Python 3.10；
- Java 8 或 Java 11；
- 建议 8 GB 及以上内存。

在仓库根目录执行：

```bash
python -m venv .venv
source .venv/bin/activate        # Windows 使用 .venv\Scripts\activate
python -m pip install -r requirements.txt
python src/run_all.py
```

运行成功后生成：

- `results/pca_coordinates.csv`：20 个样本的主成分得分；
- `results/kmeans_labels.csv` 和 `cluster_period_crosstab.csv`；
- `results/feature_importance_*.csv`：7 项产物的 MAG 重要性前 10 位；
- `results/run_summary.txt`：PCA 解释方差、轮廓系数与各产物重要性前三位；
- `outputs/mag_product_pearson_correlation.csv`：217 × 14 相关矩阵；
- `outputs/period_product_means.csv`、`period_top5_mag.csv`：阶段产物谱与优势菌；
- `outputs/rule_based_verdicts.json`：80 项功能判定及逐项支持基因；
- `outputs/verification_report.json`：自动核对报告；
- `figures_regenerated/`：重新生成的三幅 SVG 矢量图及 PNG 预览。

最后应看到 `总体结果：PASS`。若出现 `FAIL`，打开 `outputs/verification_report.json` 查看实际值、预期值和允许误差。

## 5. 论文中的关键预期结果

| 指标 | 论文报告值 |
| --- | ---: |
| 前 5 个主成分解释方差 | 18.7%、15.3%、12.3%、10.7%、8.0% |
| K-Means（k=5）轮廓系数 | 0.170 |
| ACT2—琥珀酸 Pearson r | 0.93 |
| CLOS1—丁酸 Pearson r | 0.89 |
| SPH2—乙醇 Pearson r | 0.10 |
| SPH2—己酸 Pearson r | 0.54 |
| 丁酸随机森林首位 | CLOS1，重要性 0.225 |
| 琥珀酸随机森林首位 | ACT2，重要性 0.154 |

K-Means 和随机森林使用固定随机种子 42。聚类标签本身可以置换；不同 Spark 版本、Java 环境或底层线性代数实现可能造成小幅数值差异，因此自动核对同时给出允许误差，而非仅比较显示文本。

## 6. 从原始补充材料重新预处理（可选）

仓库已包含预处理后的 CSV，因此一键复现不需要下载原始补充材料。如需检查预处理过程，从原文补充材料下载 `Table 1.XLSX`，然后执行：

```bash
python src/clean_data.py --input "Table 1.XLSX" --output-dir data_regenerated
```

该脚本会重新生成样本元信息、MAG 丰度矩阵、产物浓度和分析宽表。

## 7. 矢量图说明

`figures/` 中的 SVG 为可编辑矢量源文件，文字以路径保存。DOCX 提交版内嵌 EMF 矢量图，而非仅插入 PNG 预览。运行 `make_figures.py` 可重新生成 SVG；PNG 仅用于快速预览。

## 8. 上传前的必要检查

仓库根目录的 spark_analysis.py 为作者在 Spark 3.4.0 环境实际运行的原始脚本。上传公开仓库前，请在该环境执行一次 `python src/run_all.py`，确认自动核对通过，并保留终端输出或 `verification_report.json` 作为复现证据。若实际运行值与论文参考值存在超出允许误差的差异，应先核查环境和代码，不应直接宣称完全复现。

# GitHub 开源与教师复核操作说明

## 一、上传前必须完成

1. 解压仓库材料，确认所有文件位于同一个 `ufmp-dual-channel` 文件夹。
2. 在本人原来的 Spark 3.4.0 环境打开终端，进入该文件夹。
3. 执行：

   ```bash
   python -m pip install -r requirements.txt
   python src/run_all.py
   ```

4. 确认终端最后显示“总体结果：PASS”，并保留 `outputs/verification_report.json`。
5. 如果未通过，不要直接公开“可完全复现”的声明；先根据报告核查环境和结果差异。

## 二、创建公开仓库

1. 登录 GitHub，选择 **New repository**。
2. Repository name 建议填写：`ufmp-dual-channel`。
3. Visibility 必须选择 **Public**，否则老师无法匿名查看。
4. 创建后，将本文件夹中的全部内容上传到仓库根目录。README.md 应直接显示在仓库首页。
5. 仓库地址应为：

   ```text
   https://github.com/J123-ui/ufmp-dual-channel
   ```

网页上传时可选择 **Add file → Upload files**，一次性拖入全部文件和子文件夹并提交。不要只上传论文 DOCX；`src/`、`data/`、`reference_outputs/` 和 `figures/` 都是复现所需内容。

## 三、模拟老师检查

1. 使用浏览器的无痕窗口打开仓库地址，确认不登录也能看到。
2. 检查首页 README 是否包含研究对象、环境要求、运行命令和预期结果。
3. 确认以下文件可以下载：
   - `data/analysis_table.csv`
   - `src/spark_analysis.py`
   - `src/rule_score.py`
   - `reference_outputs/rule_based_verdicts.json`
   - `figures/图1_PCA样本分布.svg`
4. 按 README 的命令重新运行，确认得到 `outputs/verification_report.json`。
5. 建议在仓库中创建一个 Release，例如 `v1.0-course-submission`，将提交时的材料作为固定版本保存，避免后续修改影响老师复核。

## 四、论文中如何展示

仓库公开后，在论文“研究展望”之后、参考文献之前加入以下文字，并将地址与下文核对：

**数据与代码可用性**

> 本文预处理数据、PySpark 分析代码、基因证据判定规则、参考输出及矢量图源文件公开于 GitHub：https://github.com/J123-ui/ufmp-dual-channel。运行 `python src/run_all.py` 可重新计算论文结果，并生成 `outputs/verification_report.json` 供关键指标核对。论文提交对应的固定版本为 v1.0-course-submission。

摘要中的“已在 GitHub 公开”只有在仓库确实可公开访问后才能保留。不要填写尚未创建的仓库地址，也不要把网盘分享链接写成 GitHub 仓库。

## 五、老师最需要看到的证据

- 公开仓库的固定版本或提交记录；
- 一键运行命令；
- 完整数据与代码，而非只有结果截图；
- `verification_report.json` 中关键指标逐项通过；
- 三幅 SVG 矢量图及内嵌 EMF 矢量图的 DOCX；
- 论文报告值与重新计算值之间的对照。

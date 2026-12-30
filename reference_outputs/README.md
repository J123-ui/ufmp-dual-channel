# 参考输出说明

`rule_based_verdicts.json` 保存论文使用的 10 个 MAG × 8 项代谢能力判定及逐项支持基因，供 `src/verify_results.py` 进行完全一致核对。

PCA、K-Means、Pearson 相关和随机森林的论文报告值列于仓库根目录 README.md，并由 `verify_results.py` 自动核对。PCA 特征向量的正负号不影响样本结构解释；K-Means 的类别编号可以置换。不同 Spark 版本可能产生小幅数值差异，因此自动核对报告同时列出实际值、预期值和允许误差。

# -*- coding: utf-8 -*-
"""
阶段1：解析 Walters 等（2023）补充材料 Table 1.XLSX，导出分析用 CSV。
用法：python src/clean_data.py --input "Table 1.XLSX" --output-dir data
仓库已包含本步骤生成的 CSV；只有需要从原始补充材料重新预处理时才需运行。
"""
import re
import csv
import argparse
import openpyxl

parser = argparse.ArgumentParser(description="解析 UFMP 论文补充材料 Table 1")
parser.add_argument("--input", required=True, help="Table 1.XLSX 的路径")
parser.add_argument("--output-dir", default="data", help="CSV 输出目录")
args = parser.parse_args()
SRC = args.input
OUT = args.output_dir

# ---------- 阶段映射（依据论文 S7 / 正文 Period A-E） ----------
def period_of(day):
    if day is None:
        return "NA"
    if day <= 36:
        return "A"
    if 44 <= day <= 54:
        return "B"
    if 60 <= day <= 84:
        return "C"
    if 91 <= day <= 108:
        return "D"
    if day >= 114:
        return "E"
    return "NA"

def to_float(v):
    if v is None:
        return ""
    s = str(v).strip()
    if s in ("", "NA", "NaN", "nan"):
        return ""
    try:
        return round(float(s), 6)
    except ValueError:
        return s

wb = openpyxl.load_workbook(SRC, read_only=True, data_only=True)

# ================= S1：MAG 正文代码映射（以 main text code 为准） =================
ws1 = wb["Table S1"]
rows1 = list(ws1.iter_rows(values_only=True))
id2code = {}
for r in rows1[5:]:
    if r[0]:
        main_code = str(r[1]).strip() if r[1] else ""
        id2code[str(r[0]).strip()] = main_code

# ================= S6：MAG 相对丰度矩阵 =================
ws6 = wb["Table S6"]
rows6 = list(ws6.iter_rows(values_only=True))

sample_labels = rows6[4][5:25]   # Day 000 ...
sample_days = [int(float(x)) for x in rows6[5][5:25]]
platforms = rows6[7][5:25]
sras = rows6[9][5:25]

samples = []
for i, day in enumerate(sample_days):
    samples.append({
        "sample": f"Day{day}",
        "day": day,
        "period": period_of(day),
        "platform": str(platforms[i]).strip() if platforms[i] else "",
        "sra": str(sras[i]).strip() if sras[i] else "",
    })

# MAG 行：index 11 起
mag_rows = rows6[11:]
def mag_code(label):
    label = str(label).strip()
    full = re.sub(r"\s*\([^)]*\)", "", label).strip()
    m = re.search(r"\(([^)]+)\)", label)
    paren = m.group(1).strip() if m else ""
    # 优先采用 S1 中论文正文使用的代码
    s1code = id2code.get(full, "")
    if s1code:
        return s1code
    return paren if paren else full

abundance = {}   # code -> [20 values]
raw_labels = {}
for r in mag_rows:
    label = r[0]
    if label is None or str(label).strip() == "":
        continue
    full = re.sub(r"\s*\([^)]*\)", "", str(label).strip()).strip()
    code = mag_code(label)
    vals = [to_float(x) for x in r[5:25]]
    abundance[code] = vals
    raw_labels[code] = str(label).strip()

# 检查 code 重复
codes = list(abundance.keys())
print("MAG 行数(含 Unmapped):", len(codes))
dup = {c for c in codes if codes.count(c) > 1}
print("重复 code:", dup)

# ================= S5：产物 / 底物浓度 =================
ws5 = wb["Table S5"]
header_row = list(ws5.iter_rows(min_row=5, max_row=5, values_only=True))[0]
rows5 = list(ws5.iter_rows(min_row=6, values_only=True))
meta_cols = ["Sample", "Day", "Reactor"]
metab_cols = [str(c).strip() for c in header_row[3:20]]  # col4-20

metabolites = []          # 全部 CSTR 样本
metab_by_day = {}         # day -> 产物 dict
for r in rows5:
    if r[0] is None:
        continue
    day_raw = r[1]
    reactor = str(r[2]).strip() if r[2] else ""
    if reactor == "Feed" or str(day_raw).strip().upper() == "NA":
        # 饲料样本单独保留在 metabolites 里，不参与 day 关联
        rec = {"Sample": str(r[0]).strip(), "Day": "", "Reactor": reactor}
        for j, c in enumerate(metab_cols):
            rec[c] = to_float(r[3 + j])
        metabolites.append(rec)
        continue
    day = int(float(day_raw))
    rec = {"Sample": str(r[0]).strip(), "Day": day, "Reactor": reactor}
    for j, c in enumerate(metab_cols):
        rec[c] = to_float(r[3 + j])
    metabolites.append(rec)
    metab_by_day[day] = rec

print("S5 样本数:", len(metabolites), " 可按 day 关联:", len(metab_by_day))

# ================= 导出 =================
import os
os.makedirs(OUT, exist_ok=True)

# 1) metabolites.csv：产物浓度全表
with open(os.path.join(OUT, "metabolites.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=meta_cols + metab_cols)
    w.writeheader()
    for rec in metabolites:
        w.writerow(rec)

# 2) sample_metadata.csv：20 个测序样本元信息
with open(os.path.join(OUT, "sample_metadata.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=["sample", "day", "period", "platform", "sra"])
    w.writeheader()
    for s in samples:
        w.writerow(s)

# 3) 特征 MAG 列：剔除 Unmapped reads
feature_codes = [c for c in codes if c.lower() != "unmapped reads"]
print("特征 MAG 数(剔除 Unmapped):", len(feature_codes))

# 4) abundance_matrix_raw.csv：MAG × 样本（备查，含 Unmapped）
with open(os.path.join(OUT, "abundance_matrix_raw.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["mag_code", "raw_label"] + [s["sample"] for s in samples])
    for c in codes:
        w.writerow([c, raw_labels[c]] + abundance[c])

# 5) mag_abundance_wide.csv：样本 × MAG 宽表（聚类输入）
with open(os.path.join(OUT, "mag_abundance_wide.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["sample", "day", "period"] + feature_codes)
    for i, s in enumerate(samples):
        row = [s["sample"], s["day"], s["period"]]
        for c in feature_codes:
            row.append(abundance[c][i])
        w.writerow(row)

# 6) analysis_table.csv：元信息 + 丰度 + 当天产物浓度（响应变量）
with open(os.path.join(OUT, "analysis_table.csv"), "w", newline="", encoding="utf-8-sig") as f:
    header = ["sample", "day", "period"] + feature_codes + metab_cols
    w = csv.writer(f)
    w.writerow(header)
    missing = []
    for i, s in enumerate(samples):
        m = metab_by_day.get(s["day"])
        if m is None:
            missing.append(s["sample"])
        row = [s["sample"], s["day"], s["period"]]
        for c in feature_codes:
            row.append(abundance[c][i])
        for c in metab_cols:
            row.append(m[c] if m else "")
        w.writerow(row)

print("未匹配到产物的样本:", missing)
wb.close()
print("DONE ->", OUT)

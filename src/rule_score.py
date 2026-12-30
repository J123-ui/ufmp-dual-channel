# -*- coding: utf-8 -*-
"""
规则化基因证据评分：从 JGI gff 注释推断 MAG 的 8 项代谢能力。
输入：mag_products.json（由 gff 提取的去重基因产物清单，含拷贝数）
输出：rule_based_verdicts.json（每个 MAG × 能力的判定与匹配基因）

判定规则（先于数据定义）：
- 乳糖利用：β-半乳糖苷酶 且 半乳糖下游代谢酶 → 支持；两者居一 → 部分支持
- 乳酸产生：L- 或 D-乳酸脱氢酶存在 → 支持
- 乳酸利用：乳酸转运/利用系统 + 乳酸脱氢酶 → 支持；仅 LDH → 部分支持
- 乙醇产生：双功能 AdhE，或 醛脱氢酶+醇脱氢酶 → 支持；仅醇脱氢酶 → 部分支持
- 乙酸产生：磷酸乙酰转移酶 + 乙酸激酶 → 支持；居一 → 部分支持
- 丁酸产生：反向β氧化循环酶（硫解酶/HBD/巴豆酸酶/Bcd-ETF）≥3 且有末端酶
  （丁酸激酶或 CoA 转移酶）→ 支持；循环酶≥2 → 部分支持
- 链延伸产己酸：循环酶 4/4 → 支持；2–3/4 → 部分支持；<2 → 不支持
- 琥珀酸产生：还原性 TCA 支路（PEP 羧化/苹果酸脱氢酶/延胡索酸酶/延胡索酸还原酶）
  ≥3 步且含延胡索酸还原酶 → 支持；≥2 步 → 部分支持
"""
import json
import re
import argparse
from pathlib import Path

ROLE = {
    "bgal":      r"beta-galactosidase|phospho-beta-galactosidase",
    "lac_up":    r"lactose.{0,40}(permease|transport)|melibiose|raffinose",
    "gal_down":  r"galactokinase|galactose-1-phosphate|UDP-glucose 4-epimerase|UDPglucose--hexose-1-phosphate uridylyltransferase|tagatose 6-phosphate|tagatose-6-phosphate|tagatose 1,6|tagatose-1,6|galactose-6-phosphate isomerase|galactose mutarotase",
    "ldh":       r"[Ll]-lactate dehydrogenase|[Dd]-lactate dehydrogenase|lactate dehydrogenase",
    "lac_util":  r"lactate permease|lactate utilization|lactate racemase|lactyl-CoA",
    "adhE":      r"acetaldehyde dehydrogenase/alcohol dehydrogenase",
    "aldh":      r"aldehyde dehydrogenase \(NAD|acyl-CoA reductase-like NAD-dependent aldehyde dehydrogenase",
    "adh":       r"alcohol dehydrogenase",
    "pta":       r"phosphate acetyltransferase|phosphotransacetylase",
    "ack":       r"acetate kinase",
    "thiolase":  r"acetyl-CoA C-acetyltransferase|thiolase",
    "hbd":       r"3-hydroxybutyryl-CoA dehydrogenase|3-hydroxyacyl-CoA dehydrogenase",
    "crotonase": r"3-hydroxybutyryl-CoA dehydratase|enoyl-CoA hydratase|crotonase",
    "bcd_etf":   r"butyryl-CoA dehydrogenase|electron transfer flavoprotein",
    "term_but":  r"butyrate kinase|butyryl-CoA:acetate CoA-transferase|CoA-transferase|CoA transferase",
    "pep_carb":  r"phosphoenolpyruvate carboxylase|phosphoenolpyruvate carboxykinase|pyruvate carboxylase",
    "mdh":       r"malate dehydrogenase",
    "fumarase":  r"fumarate hydratase",
    "frd":       r"fumarate reductase|succinate dehydrogenase ?/ ?fumarate reductase",
}

CAPS = ["lactose_utilization", "lactate_production", "lactate_utilization",
        "ethanol_production", "acetate_production", "butyrate_production",
        "caproate_chain_elongation", "succinate_production"]


def hits(products, role):
    return sorted(p for p in products if re.search(ROLE[role], p, re.I))


def judge(products):
    h = {r: hits(products, r) for r in ROLE}
    out = {}
    v = "支持" if h["bgal"] and h["gal_down"] else ("部分支持" if h["bgal"] or h["gal_down"] else "不支持")
    out["lactose_utilization"] = (v, h["bgal"] + h["lac_up"] + h["gal_down"])
    out["lactate_production"] = ("支持" if h["ldh"] else "不支持", h["ldh"])
    v = "支持" if h["lac_util"] and h["ldh"] else ("部分支持" if h["ldh"] else "不支持")
    out["lactate_utilization"] = (v, h["lac_util"] + h["ldh"])
    v = "支持" if h["adhE"] or (h["aldh"] and h["adh"]) else ("部分支持" if h["adh"] else "不支持")
    out["ethanol_production"] = (v, h["adhE"] + h["aldh"] + h["adh"])
    v = "支持" if h["pta"] and h["ack"] else ("部分支持" if h["pta"] or h["ack"] else "不支持")
    out["acetate_production"] = (v, h["pta"] + h["ack"])
    cyc = sum(bool(x) for x in [h["thiolase"], h["hbd"], h["crotonase"], h["bcd_etf"]])
    term = bool(h["term_but"])
    v = "支持" if cyc >= 3 and term else ("部分支持" if cyc >= 2 or (cyc >= 1 and term) else "不支持")
    out["butyrate_production"] = (v, h["thiolase"] + h["hbd"] + h["crotonase"] + h["bcd_etf"] + h["term_but"])
    v = "支持" if cyc == 4 else ("部分支持" if cyc >= 2 else "不支持")
    out["caproate_chain_elongation"] = (v, h["thiolase"] + h["hbd"] + h["crotonase"] + h["bcd_etf"])
    steps = sum(bool(x) for x in [h["pep_carb"], h["mdh"], h["fumarase"], h["frd"]])
    v = "支持" if steps >= 3 and h["frd"] else ("部分支持" if steps >= 2 else "不支持")
    out["succinate_production"] = (v, h["pep_carb"] + h["mdh"] + h["fumarase"] + h["frd"])
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="UFMP 优势 MAG 的规则化基因证据评分")
    parser.add_argument("--input", default="data/mag_products.json", help="基因产物清单 JSON")
    parser.add_argument("--output", default="outputs/rule_based_verdicts.json", help="判定结果 JSON")
    args = parser.parse_args()
    data = json.load(open(args.input, encoding="utf-8"))
    result = {}
    for mag, d in data.items():
        j = judge(d["products"])
        result[mag] = {c: {"verdict": j[c][0], "genes": j[c][1]} for c in CAPS}
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    json.dump(result, open(output, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    CN = {"支持": "●", "部分支持": "◐", "不支持": "○"}
    print("MAG\t" + "\t".join(c[:9] for c in CAPS))
    for mag in sorted(result):
        print(mag + "\t" + "\t".join(CN[result[mag][c]["verdict"]] for c in CAPS))
    print("已保存：", output)

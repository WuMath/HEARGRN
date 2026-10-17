"""Build the supplement using only each method's top-20% ranked edges."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "code/result"
PAPER = ROOT / "paper"
BMMC = RESULT / "bmmc_full_benchmark/abduct_score_tuning/abductgrn_multiome_rescue_m1_a05_b01/full_method_score_table.csv"
BEELINE = RESULT / "beeline_expanded_truth_2026-10-07/summary.csv"
PREFIX_RUNS = RESULT / "top20_auroc_all_2026-10-12/per_run.csv"
OUT_TEX = PAPER / "HEARGRN_Supplementary_Material.tex"
OUT_CSV = PAPER / "HEARGRN_Supplementary_Benchmark_Scores.csv"

BMMC_DATA = ("CD4+ T activated", "CD4+ T naive")
CURATED = ("GSD", "HSC")
SYNTHETIC = ("dyn-CY",)
DATASETS = BMMC_DATA + CURATED + SYNTHETIC
METHODS = ("HEARGRN", "GENIE3", "GRNBoost2", "Pando", "FigR", "CellOracle")
METRICS = ("precision", "recall", "f1", "f01")
LABELS = {
    "CD14+ Mono": r"CD14$^+$ Mono",
    "CD4+ T activated": r"CD4$^+$ T activated",
    "CD4+ T naive": r"CD4$^+$ T naive",
    "Naive CD20+ B": r"Naive CD20$^+$ B",
}


def canonical(name: str) -> str:
    if name.startswith("AbductGRN"):
        return "AbductGRN"
    return "CellOracle" if name == "CellOracle-allTF" else name


def f01(precision: float, recall: float) -> float:
    denominator = .01 * precision + recall
    return 1.01 * precision * recall / denominator if denominator else 0.


def assemble() -> pd.DataFrame:
    bmmc = pd.read_csv(BMMC)
    beeline = pd.read_csv(BEELINE)
    runs = pd.read_csv(PREFIX_RUNS)
    if (len(bmmc), len(beeline), len(runs)) != (24, 40, 424):
        raise AssertionError("Unexpected frozen source row counts")
    records: list[dict] = []

    for _, row in bmmc.iterrows():
        dataset, method = str(row.cell_type), canonical(str(row.method))
        if dataset not in BMMC_DATA:
            continue
        precision, recall = float(row.precision_at_k), float(row.recall_at_k)
        records.append(dict(
            dataset=dataset, group="BMMC", method=method, status="evaluated",
            n_repeats=1, n_pairs=int(row.n_covered_pairs), top_k=int(row.top_k),
            precision=precision, recall=recall, f1=float(row.f1_at_k),
            f01=f01(precision, recall),
        ))

    for _, row in beeline.iterrows():
        dataset, method = str(row.network), canonical(str(row.method))
        if dataset not in CURATED + SYNTHETIC:
            continue
        matched = runs.loc[runs.dataset.eq(dataset) & runs.method.eq(method)]
        if len(matched) != 10 or matched.n_pairs.nunique() != 1 or matched.top_k.nunique() != 1:
            raise AssertionError(f"Invalid repeats: {dataset} {method}")
        record = dict(
            dataset=dataset,
            group="BEELINE curated" if dataset in CURATED else "BEELINE synthetic",
            method=method, status="evaluated", n_repeats=10,
            n_pairs=int(matched.n_pairs.iloc[0]), top_k=int(matched.top_k.iloc[0]),
        )
        for metric, source in (("precision", "precision_at_k"),
                               ("recall", "recall_at_k"),
                               ("f1", "f1_at_k"), ("f01", "f01_at_k")):
            record[metric] = float(row[f"{source}_mean"])
            record[metric + "_sd"] = float(row[f"{source}_std"])
        records.append(record)

    measured = pd.DataFrame(records)
    if len(measured) != 24 or measured.duplicated(["dataset", "method"]).any():
        raise AssertionError("Incomplete evaluated inventory")
    if not np.isfinite(measured[list(METRICS)].to_numpy(float)).all():
        raise AssertionError("Nonfinite reported top-20% metric")
    measured["method"] = measured["method"].replace({"AbductGRN": "HEARGRN"})
    indexed = measured.set_index(["dataset", "method"])
    all_rows = []
    for dataset in DATASETS:
        for method in METHODS:
            if (dataset, method) in indexed.index:
                all_rows.append(dict(indexed.loc[(dataset, method)].to_dict(),
                                     dataset=dataset, method=method))
            else:
                if method not in ("Pando", "FigR") or dataset in BMMC_DATA:
                    raise AssertionError(f"Unexpected missing method: {dataset} {method}")
                all_rows.append(dict(
                    dataset=dataset, method=method,
                    group="BEELINE curated" if dataset in CURATED else "BEELINE synthetic",
                    status="not_run_missing_paired_ATAC",
                ))
    result = pd.DataFrame(all_rows)
    if len(result) != 30 or result.status.eq("evaluated").sum() != 24:
        raise AssertionError("Unexpected expanded inventory")
    return result[["dataset", "group", "method", "status", "n_repeats",
                   "n_pairs", "top_k", *METRICS]]


def latex_rows(frame: pd.DataFrame, datasets: tuple[str, ...]) -> str:
    indexed = frame.set_index(["dataset", "method"])
    output = []
    for dataset in datasets:
        for method in METHODS:
            row = indexed.loc[(dataset, method)]
            if row.status != "evaluated":
                cells = [r"\multicolumn{4}{c}{未运行$^{\dagger}$}"]
            else:
                cells = []
                for metric in METRICS:
                    value = float(row[metric])
                    cells.append(f"{value:.4f}")
            output.append(" & ".join([LABELS.get(dataset, dataset), method, *cells]) + r" \\")
        if dataset != datasets[-1]:
            output.append(r"\midrule")
    return "\n".join(output)


def latex_table(frame: pd.DataFrame, datasets: tuple[str, ...],
                caption: str, label: str) -> str:
    return (r"""\clearpage
\begin{landscape}
\scriptsize
\setlength{\tabcolsep}{3pt}
\begin{longtable}{llcccc}
\caption{""" + caption + r"""}\label{""" + label + r"""}\\
\toprule
数据 & 方法 & Precision & Recall & $F_1$ & $F_{0.1}$\\
\midrule
\endfirsthead
\multicolumn{6}{l}{续表}\\
\toprule
数据 & 方法 & Precision & Recall & $F_1$ & $F_{0.1}$\\
\midrule
\endhead
""" + latex_rows(frame, datasets) + r"""
\bottomrule
\end{longtable}
\end{landscape}
""")


def main() -> None:
    frame = assemble()
    frame.to_csv(OUT_CSV, index=False)
    content = r"""\documentclass[UTF8,11pt,a4paper]{ctexart}
\usepackage{amsmath,booktabs,longtable,pdflscape,geometry,array}
\geometry{left=1.9cm,right=1.9cm,top=2cm,bottom=2cm}
\renewcommand{\thetable}{S\arabic{table}}
\title{HEARGRN 补充材料：Benchmark 评价与独立案例输入}
\author{}
\date{}
\begin{document}
\maketitle

表 S1 汇总 CD4$^+$ T activated、CD4$^+$ T naive、GSD、HSC 和 dyn-CY 五套数据中已运行方法的前 20\% 边评价；表 S2、S3 记录两个独立案例的输入与网络覆盖。每套 benchmark 数据在共同有向评价空间中有 $N$ 条边，每种方法按各自分数取最高的 $K=\lceil0.2N\rceil$ 条。Precision、Recall、$F_1$ 和 $F_{0.1}$ 以这 $K$ 条预测边和完整参考阳性集合计算；若第 $K$ 条处同分，真阳性数按边界随机选择的期望计算。

BMMC 的两个细胞类型报告固定面板上的点估计，BEELINE 三套网络报告十个独立生成重复的均值，不绘制或列出区间和误差线。BMMC 的 HEARGRN 行使用了 RNA、启动子 motif 和发现集 ATAC；多组学加分权重由包含这两类细胞的结构参考选择，故这些数值只作开发面板上的探索性比较，不能作为相对其他方法的独立优效证据。未运行的 Pando 和 FigR 仅出现在缺少配对 ATAC 的 BEELINE 数据中，以 $^{\dagger}$ 标记，不作为零分。BMMC 参考中的其余边未获结构阳性标记，不能视为实验证实的负边；BEELINE 的非边仅由相应仿真网络及评价空间定义。

机器可读表同时给出每套数据的 $N$ 和 $K$。GSD 有 $N=78$、$P_+=K=16$；dyn-CY 有 $N=30$、$P_+=K=6$。因此，两套数据的四项固定预算分类指标在每次重复内相等。这是分母恰好相同造成的，并非四项独立优势。
"""
    content += latex_table(frame, DATASETS,
        "五套 benchmark 数据的前 20\\% 边评价。BEELINE 数值为十重复均值，不显示区间或误差线。",
        "tab:supp_five_top20")
    content += r"""
\clearpage
\section*{独立案例的输入与网络覆盖}
表 S2、S3 记录两个仅 RNA 案例各情境的输入面板和固定查询预算下的网络覆盖。目标数为差异表达筛选得到的输入目标数；模块目标数为实际进入模块构建的目标数。输入对为 TF 数与输入目标数之积。候选边已通过发现集筛选，已测边已完成预测增益和稳定性两项必要证据查询；\texttt{Supported} 是满足本次运行支持规则的边数。

\begin{table}[htbp]
\centering\small
\setlength{\tabcolsep}{5pt}
\caption{小鼠 HSPC 三条轨迹的输入面板与网络覆盖。}
\label{tab:mouse_case_scope}
\begin{tabular}{lrrrrrrr}\toprule
轨迹 & TF & 目标 & 模块目标 & 输入对 & 候选边 & 已测边 & Supported\\\midrule
E & 324 & 1320 & 1320 & 427680 & 15173 & 481 & 288\\
GM & 332 & 675 & 675 & 224100 & 26384 & 433 & 178\\
L & 326 & 1395 & 1395 & 454770 & 33212 & 447 & 197\\\bottomrule
\end{tabular}
\end{table}

\begin{table}[htbp]
\centering\small
\setlength{\tabcolsep}{5pt}
\caption{人 hESC 三个分化时间窗的输入面板与网络覆盖。}
\label{tab:hesc_case_scope}
\begin{tabular}{lrrrrrrr}\toprule
时间窗 & TF & 目标 & 模块目标 & 输入对 & 候选边 & 已测边 & Supported\\\midrule
$0$--$24$ h & 1203 & 4268 & 4238 & 5134404 & 57957 & 454 & 172\\
$36$ h & 1241 & 4039 & 4038 & 5012399 & 123906 & 394 & 90\\
$72$--$96$ h & 1208 & 3406 & 3403 & 4114448 & 122797 & 417 & 146\\\bottomrule
\end{tabular}
\end{table}
"""
    content += "\n" + r"\end{document}" + "\n"
    OUT_TEX.write_text(content, encoding="utf-8")
    print(f"datasets={len(DATASETS)} evaluated=24 not_run=6")
    print(OUT_TEX)


if __name__ == "__main__":
    main()

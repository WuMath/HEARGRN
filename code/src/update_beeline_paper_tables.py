"""Embed the frozen ten-network BEELINE benchmark tables in V9 LaTeX."""

from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT.parent / "paper" / "AbductGRN_Complete_Chinese_LaTeX_V9.tex"
RESULTS = ROOT / "result" / "beeline_expanded_truth_2026-10-07"
START = r"\FloatBarrier" + "\n" + r"{\color{red}\subsection{BEELINE 仿真生成网络的完整真值评价}"
END = "\n\n" + r"\FloatBarrier" + "\n" + r"\subsection{四类 BMMC 的描述性可视化}"
METRICS = ("precision_at_k", "recall_at_k", "f1_at_k", "f01_at_k", "ap", "auroc")


def table(summary: pd.DataFrame, runs: pd.DataFrame, families: tuple[str, ...],
          label: str, caption: str) -> str:
    lines = [r"\begin{table}[H]\centering\scriptsize", rf"\caption{{{caption}}}",
             rf"\label{{{label}}}",
             r"\resizebox{\linewidth}{!}{\begin{tabular}{llrrrrrr}\toprule",
             r"网络 (评价对/阳性) & 方法 & Precision & Recall & $F_1$ & $F_{0.1}$ & AP & AUROC\\\midrule"]
    for fi, family in enumerate(families):
        if fi:
            lines.append(r"\midrule")
        subset = summary[summary.network == family]
        first = runs[runs.network == family].iloc[0]
        for i, (_, row) in enumerate(subset.iterrows()):
            network = f"{family} ({int(first.n_pairs)}/{int(first.n_positives)})" if i == 0 else ""
            values = [rf"${row[m + '_mean']:.3f}\pm{row[m + '_std']:.3f}$"
                      for m in METRICS]
            lines.append(" & ".join([network, row.method, *values]) + r"\\")
    lines += [r"\bottomrule", r"\end{tabular}}", r"\end{table}"]
    return "\n".join(lines)


def main() -> None:
    summary = pd.read_csv(RESULTS / "summary.csv")
    runs = pd.read_csv(RESULTS / "per_run.csv")
    expected = ("GSD", "HSC", "mCAD", "VSC", "dyn-BF", "dyn-BFC",
                "dyn-CY", "dyn-LI", "dyn-LL", "dyn-TF")
    if set(summary.network) != set(expected):
        raise ValueError("Expected ten complete-truth network families")
    if not (runs.groupby(["network", "method"]).size() == 10).all():
        raise ValueError("Expected ten runs per reported method and network")
    curated = table(summary, runs, expected[:4], "tab:beeline_gold_current",
                    "BEELINE 四套 curated BoolODE 网络的完整生成真值评价。每种网络 10 个 2000 细胞重复；各格为均值$\\pm$样本标准差。固定 top-20\\% 预算计算 Precision、Recall、$F_1$ 和 $F_{0.1}$，AP/AUROC 使用全排序。CellOracle-allTF 仅在先前 GSD/HSC 运行中可用。")
    synthetic = table(summary, runs, expected[4:], "tab:beeline_gold_synthetic",
                      "BEELINE 六套动态仿真网络的完整生成真值评价。每种网络 10 个 500 细胞重复；全部观测基因均可作候选调控者，排除自环。指标、边预算和汇总方式同表~\\ref{tab:beeline_gold_current}。")
    section = "\n".join([
        START,
        r"\label{sec:beeline_gold_benchmark}",
        r"\paragraph{数据与候选空间。}扩展 BEELINE 完整生成真值评价至四套 curated BoolODE 网络（GSD、HSC、mCAD、VSC）和六套动态仿真网络（dyn-BF、dyn-BFC、dyn-CY、dyn-LI、dyn-LL、dyn-TF）\cite{Pratapa2020}。前者各有 10 个 2000 细胞生成重复，后者固定使用 10 个 500 细胞重复；同一家族的重复共享生成拓扑。curated 网络沿用与生成边真值独立的 JASPAR motif 名称精确匹配规则，仅评价 TF$\to$非 TF 目标；动态网络的 $g1,\ldots$ 标签没有可独立匹配的真实 TF 注释，故采用全部观测基因作为候选调控者和目标、排除自环。两种候选空间分别解释，不跨网络平均。所用本地表达文件与官方 BEELINE v4 逐字节一致，六套动态网络的生成边亦与官方 v4 文件一致。",
        r"\paragraph{方法与计分。}GSD/HSC 和 dyn-BF 使用此前冻结的 AbductGRN-RNA 预测；其余网络按相同预定模型配置运行，不读取生成真值来选 TF 或拟合分数。GENIE3、GRNBoost2 在每个网络上使用相同的 TF--目标评价对，缺失预测记零；它们使用全部输入细胞，而 AbductGRN 内部划分发现集与推断集，故训练数据预算不同。先前 CellOracle-allTF 回归变体只有 GSD/HSC 的冻结运行，不作为十网络共同对照。BEELINE 没有配对 ATAC，不运行 BMMC 多组学扩展；Pando 和 FigR 所需的可及峰信息亦不可用\cite{Fleck2023,Kartha2022}。另有真实单细胞表达与 ChIP 的部分阳性参考，缺少完整负边真值，未混入本组完整真值的 precision/recall 评价。",
        r"在各网络及重复的同一有向评价空间 $\Omega$ 内，由原始生成网络重建标签并核对保存的预测标签。固定 $K=\lceil0.2|\Omega|\rceil$；所有零分边保留，边界并列分数按随机截断的期望真阳性计分。Precision、Recall、$F_1$ 和按式~\eqref{eq:rescue_fbeta} 定义的 $F_{0.1}$ 均在此固定预算下计算；AP 和 AUROC 使用全排序。先逐重复计算，再报告 10 次的均值与样本标准差。网络非边只在相应仿真生成拓扑和受限评价空间内作负例。",
        curated,
        synthetic,
        r"\paragraph{结果与局限。}在固定预算 $F_1$ 和 $F_{0.1}$ 上，AbductGRN-RNA 于 GSD、HSC、dyn-CY 高于两种树模型；mCAD 与两者相同，VSC 与 GRNBoost2 相同。按 AP 比较，AbductGRN-RNA 只在 mCAD、VSC、dyn-CY 三套网络最高；在 dyn-BF、dyn-BFC、dyn-LI、dyn-LL、dyn-TF 上明显低于至少一种树模型。结构阳性候选召回在这十套网络依次为 GSD $.475$、HSC $.533$、mCAD $.633$、VSC $1.000$、dyn-BF $.280$、dyn-BFC $.187$、dyn-CY $.433$、dyn-LI $.200$、dyn-LL $.061$、dyn-TF $.235$；dyn-LL 的低召回表明候选生成是主要瓶颈。mCAD 与 VSC 分别只有 6 和 12 个可评价方向对，固定预算指标具有较大离散性。同一家族的重复共享拓扑，表中标准差不能代表跨拓扑泛化。GSD/HSC 和 dyn-BF 曾参与此前的方法开发；其余网络虽为本次补充，整组分析仍缺少预先锁定配置后的独立外部验证，不能将其解释为跨拓扑泛化优势。",
        "}",
    ])
    source = PAPER.read_text(encoding="utf-8")
    if source.count(START) != 1 or source.count(END) != 1:
        raise ValueError("Could not uniquely locate BEELINE result section")
    before, rest = source.split(START, 1)
    _, after = rest.split(END, 1)
    PAPER.write_text(before + section + END + after, encoding="utf-8")
    print(f"Updated {PAPER} with 10-network benchmark")


if __name__ == "__main__":
    main()

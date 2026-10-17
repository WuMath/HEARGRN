"""Report F1 and F0.1 separately for each BMMC cell type.

The six published benchmark rows are read only. The tau=0 AbductGRN
sensitivity run is displayed separately within each cell-type section.
"""

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("result/bmmc_full_benchmark")
OUT = ROOT / "abduct_score_tuning" / "per_cell_fbeta_report.md"
METHODS = ("AbductGRN", "GENIE3", "GRNBoost2", "Pando", "FigR", "CellOracle")
FRACTIONS = (.001, .005, .01, .02, .05, .1, .2, .5)


def fbeta(precision: float, recall: float, beta: float) -> float:
    b2 = beta * beta
    denominator = b2 * precision + recall
    return float((1 + b2) * precision * recall / denominator) if denominator else 0.0


def tied_topk(y: np.ndarray, scores: np.ndarray, fraction: float) -> tuple[float, float]:
    """Expected F1/F0.1 when the cutoff intersects a score tie."""
    order = np.argsort(-scores, kind="stable")
    ranked_scores, ranked_y = scores[order], y[order]
    starts = np.r_[0, np.flatnonzero(np.diff(ranked_scores) != 0) + 1]
    ends = np.r_[starts[1:], len(y)]
    positives = np.add.reduceat(ranked_y, starts)
    prior = np.r_[0, np.cumsum(positives)[:-1]]
    k = max(1, int(np.ceil(len(y) * fraction)))
    i = int(np.searchsorted(ends, k, side="left"))
    tp = float(prior[i] + (k - starts[i]) * positives[i] / (ends[i] - starts[i]))
    precision, recall = tp / k, tp / int(y.sum())
    return fbeta(precision, recall, 1), fbeta(precision, recall, .1)


def fmt(row: pd.Series, metric: str, winner: str) -> str:
    value = f"{row[metric]:.4f}"
    return f"**{value}**" if row["method"] == winner else value


def main() -> None:
    original = pd.read_csv(ROOT / "full_method_score_table.csv")
    variant = pd.read_csv(ROOT / "abduct_score_tuning" / "abductgrn_tau_module_0"
                          / "variant_development_metrics.csv")
    variant = variant.loc[variant.configuration.eq("abductgrn_tau_module_0")].copy()
    assert set(original.method) == set(METHODS)
    assert set(variant.cell_type) == set(original.cell_type)
    original["f01_at_k"] = [fbeta(p, r, .1) for p, r in
                            zip(original.precision_at_k, original.recall_at_k)]
    variant["f01_at_k"] = [fbeta(p, r, .1) for p, r in
                           zip(variant.precision_at_k, variant.recall_at_k)]
    all_scores = pd.read_csv(ROOT / "full_scored_pairs.csv")

    lines = ["# 四类 BMMC 细胞的逐类 F1 与 F0.1 评价", "",
             "六方法原评分表保持不变。每类细胞只与本类的结构参考边比较。"
             "F0.1 = 1.01PR/(0.01P+R)，其中 P、R 为同一 Top 20% 边集合的 precision、recall。"
             "同分边在截断处按期望真阳性数分摊。粗体表示六种原方法中的最高值；"
             "模块阈值 0 的 AbductGRN 为另行拟合的敏感性结果。", ""]
    for context in sorted(original.cell_type.unique()):
        rows = original.loc[original.cell_type.eq(context)].copy()
        assert len(rows) == len(METHODS)
        rows["order"] = rows.method.map({name: i for i, name in enumerate(METHODS)})
        rows = rows.sort_values("order")
        ab = rows.loc[rows.method.eq("AbductGRN")].iloc[0]
        alt = variant.loc[variant.cell_type.eq(context)].iloc[0]
        winners = {metric: rows.loc[rows[metric].idxmax(), "method"] for metric in
                   ("ap", "precision_at_k", "recall_at_k", "f1_at_k", "f01_at_k")}
        rna_only = rows.loc[rows.method.isin(("AbductGRN", "GENIE3", "GRNBoost2"))]
        rna_f1_winner = rna_only.loc[rna_only.f1_at_k.idxmax(), "method"]
        rna_f01_winner = rna_only.loc[rna_only.f01_at_k.idxmax(), "method"]
        lines += [f"## {context}", "",
                  f"参考覆盖边 {int(ab.n_covered_pairs):,} 条，结构阳性 {int(ab.structural_positives):,} 条；"
                  f"Top 20% 取 {int(ab.top_k):,} 条。", "",
                  "| 方法 | AP | Precision | Recall | F1 | F0.1 |",
                  "|---|---:|---:|---:|---:|---:|"]
        for _, row in rows.iterrows():
            cells = [fmt(row, metric, winners[metric]) for metric in
                     ("ap", "precision_at_k", "recall_at_k", "f1_at_k", "f01_at_k")]
            lines.append("| " + row.method + " | " + " | ".join(cells) + " |")
        lines += [f"| AbductGRN（模块阈值 0） | {alt.ap:.4f} | "
                  f"{alt.precision_at_k:.4f} | {alt.recall_at_k:.4f} | "
                  f"{alt.f1_at_k:.4f} | {alt.f01_at_k:.4f} |", "",
                  f"六方法最高 F1：{winners['f1_at_k']}；最高 F0.1：{winners['f01_at_k']}。"
                  f"原 AbductGRN 与最高值分别相差 "
                  f"{rows.f1_at_k.max() - ab.f1_at_k:.4f} 和 "
                  f"{rows.f01_at_k.max() - ab.f01_at_k:.4f}。"
                  f"仅在 RNA-only 三方法中，F1 最高为 {rna_f1_winner}，"
                  f"F0.1 最高为 {rna_f01_winner}。", "",
                  f"原 AbductGRN 在参考覆盖边中有非零分数的边为 {int(ab.nonzero_scores):,} 条，"
                  f"少于 Top 20% 的 {int(ab.top_k):,} 条；剩余名额落在零分同分组。", ""]

        by_method = {}
        for method, group in all_scores.loc[all_scores.cell_type.eq(context)].groupby("method"):
            y = group.reference_status.eq("structural_positive").to_numpy(dtype=int)
            scores = group.score.to_numpy(dtype=float)
            by_method[method] = [tied_topk(y, scores, fraction) for fraction in FRACTIONS]
        assert set(by_method) == set(METHODS)
        orig_pairs = all_scores.loc[all_scores.cell_type.eq(context) &
                                    all_scores.method.eq("AbductGRN"),
                                    ["regulator", "target", "reference_status"]]
        group_folder = context.replace(" ", "_").replace("+", "plus")
        alt_pairs = pd.read_csv(ROOT / group_folder / "abductgrn_tau_module_0"
                                / "predicted_edges.csv", usecols=["regulator", "target", "score"])
        joined = orig_pairs.merge(alt_pairs, on=["regulator", "target"], how="left",
                                  validate="one_to_one")
        y_alt = joined.reference_status.eq("structural_positive").to_numpy(dtype=int)
        s_alt = joined.score.fillna(0).to_numpy(dtype=float)
        by_method["AbductGRN（阈值 0）"] = [tied_topk(y_alt, s_alt, fraction)
                                             for fraction in FRACTIONS]
        assert np.isclose(by_method["AbductGRN"][6][0], ab.f1_at_k)
        assert np.isclose(by_method["AbductGRN"][6][1], ab.f01_at_k)
        assert np.isclose(by_method["AbductGRN（阈值 0）"][6][0], alt.f1_at_k)
        lines += ["预设 Top-k 比例敏感性（六种原方法及阈值 0 变体）：", "",
                  "| Top-k 比例 | F1 最高方法 | F1 | F0.1 最高方法 | F0.1 |",
                  "|---:|---|---:|---|---:|"]
        for i, fraction in enumerate(FRACTIONS):
            name1 = max(by_method, key=lambda name: by_method[name][i][0])
            name01 = max(by_method, key=lambda name: by_method[name][i][1])
            lines.append(f"| {fraction:.1%} | {name1} | {by_method[name1][i][0]:.4f} | "
                         f"{name01} | {by_method[name01][i][1]:.4f} |")
        lines.append("")

    lines += ["## 解释范围", "",
              "四类细胞均未发现 AbductGRN 在六方法比较中的 F1 或 F0.1 第一；"
              "阈值 0 变体也没有改变这一结论。调高某一类细胞的分数前先查看同一类参考标签，"
              "会造成事后选参偏倚，不应作为独立 benchmark 结果。", "",
              "结构参考由 motif、promoter contact 和 ATAC 组成，未标注边并非经实验证实的负边。"
              "Pando、CellOracle 等方法使用与结构参考相近的输入证据，而当前 AbductGRN 为 RNA-only；"
              "该比较存在证据模态不对称。要验证真正的调控边，还需与模型输入独立的 ChIP 或扰动数据。", "",
              "来源：`full_method_score_table.csv`、`full_scored_pairs.csv` 和"
              "`abduct_score_tuning/abductgrn_tau_module_0/variant_development_metrics.csv`。", ""]
    OUT.write_text("\n".join(lines), encoding="utf-8")
    print(OUT)


if __name__ == "__main__":
    main()

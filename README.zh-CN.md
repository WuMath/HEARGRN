# HEARGRN

[English](README.md) | [中文执行手册](docs/RUNNING.zh-CN.md) | [English manual](docs/RUNNING.md)

HEARGRN 从表达数据推断转录因子（TF）–靶基因候选网络。RNA 核心流程结合共表达模块、重复稀疏加性拟合、使用不同细胞的候选发现与证据评价，以及明确的候选证据状态。有 TF 结合 motif 和配对染色质可及性数据时，可使用可选后处理扩展候选并调整排序。

本仓库包含研究代码、benchmark 适配程序、案例分析与论文绘图脚本，并提供用于重绘已报告比较的小型冻结评分表。原始测序数据、大型网络结果、软件环境和论文源文件不随仓库发布。

## 快速开始

使用 **Python 3.11 或更高版本**。以下命令均在仓库根目录执行，建议使用独立环境。

```text
python -m venv .venv
```

Windows PowerShell 使用 `.venv\Scripts\Activate.ps1` 激活，Linux/macOS 使用 `source .venv/bin/activate`，随后执行：

```text
python -m pip install -e ".[analysis,plots,test]"
python tools/check_environment.py
python -m heargrn --input examples/toy --tfs examples/toy/tfs.txt --config configs/toy.json --output code/result/toy
```

示例为人工生成数据，仅检验流程能否运行。输出包含 `predicted_edges.csv`、模型信息、拆分索引和证据记录。已有非空输出目录需要明确使用 `--force` 或另选输出位置。

## 重绘 benchmark 图

```text
python tools/prepare_frozen_benchmarks.py
python render_heargrn_paper_figures.py --benchmark-only
```

八张 PDF 统一输出至 **`code/paper_result/`**，对应两类 CD4+ T 细胞、三套 BEELINE 生成网络和三个细胞系。上述命令仅重绘保存的评分，不重新训练模型或改变指标。图中展示评价空间内按分数取前 20% 边的 Precision、Recall、F1 和 F0.1。无配对 ATAC 的 BEELINE 数据保留 Pando 和 FigR 的 NA 位置，不输出 AUROC 子图。

## 运行案例分析

按执行手册准备外部输入后运行：

```text
python run_mouse_figure3_analysis.py --check
python run_mouse_figure3_analysis.py
python tools/run_script.py run_hesc_case_analysis.py --fit --refresh-enrichment
python render_hesc_figure4.py
```

每个案例的六张独立 PDF 保存至 `code/paper_result/`。已经完整完成的拟合会复用。重新进行 GO/KEGG 富集需要联网，注释数据库更新可能使结果发生变化。缓存重绘及完整输入要求见执行手册。

## 目录结构

| 路径 | 用途 |
| --- | --- |
| `code/src/heargrn/` | RNA 模型、配置、路径和命令行入口 |
| `code/src/abductgrn/` | 原模型名称的兼容导入 |
| `code/src/` | 数据处理、对比方法、评分、分析、绘图及历史开发脚本 |
| `configs/` | 示例配置与实际实验记录的参数 |
| `examples/` | 人工示例及带校验值的冻结评分表 |
| `tools/` | 环境检查和运行辅助工具 |
| `docs/` | 中英文手册、数据来源、脚本索引、整理与验证记录 |
| `code/paper_result/` | 生成的论文子图，不提交到 Git |

模型显示名称统一为 **HEARGRN**。历史文件名及冻结结果中的 `AbductGRN` 保留以便追溯，绘图时转换为 HEARGRN。当前仓库网址也保留原名称。

## 复现与结果解释

RNA 得分反映预测与重采样证据，`Supported` 为操作性状态，不等于直接 TF 结合或经过校准的因果概率。按细胞拆分也不等于供者独立验证。BMMC 多组学扩展在开发结构参考上确定，其比较应结合这一开发过程解释。细胞系使用 SCENIC+ 处理的 benchmark 输入和启动子 ChIP 参考，未标注配对不等于实验确证的负边。

核心模型与源项目快照一致。此次整理调整路径、导出与入口，并取消绘图中“必须由 HEARGRN 排名第一”的限制，冻结评分值未变。重新训练与重绘历史评分是两个不同流程，实际验证范围见[验证记录](docs/VALIDATION.md)。

## 引用与使用

软件引用信息见 `CITATION.cff`，计划提交的仓库为 [WuMath/AbductGRN](https://github.com/WuMath/AbductGRN)。本地整理不自动推送 GitHub。

**本次暂不添加许可证。** 源码可见不意味着已授予使用、修改或再分发许可。外部数据与依赖仍适用各自的使用条款。

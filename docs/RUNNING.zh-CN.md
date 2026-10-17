# 执行手册

[English](RUNNING.md) · [项目说明](../README.zh-CN.md)

## 1. 选择运行范围

| 目的 | 对应章节 | 外部输入 |
| --- | --- | --- |
| 检查 RNA 流程 | 第 3 节人工示例 | 无 |
| 重绘八套 benchmark 图 | 第 4 节 | 仓库已包含冻结评分表 |
| 拟合自己的 RNA 数据 | 第 3 节 | 归一化表达、独立 TF 名单 |
| 重算小鼠与 hESC 案例 | 第 5 节 | BEELINE 矩阵、TF 注释、富集服务 |
| 重跑 benchmark 方法 | 第 6–8 节 | RNA、适用时的 ATAC、先验、评价参考及独立对照环境 |
| 导出论文全部子图 | 第 9 节 | 完整案例结果、原表达输入及冻结评分 |

安装不自动启动完整实验。冻结表用于重现保存的比较，重新拟合则属于新的计算，依赖版本或历史代码变化可能影响数值。`configs/recorded/` 保存实际结果摘要中的配置。部分较早摘要没有记录当前 `Config` 的所有字段，未记录字段会采用当前默认值。

## 2. 环境与路径

除特别说明外，命令均在仓库根目录执行。要求 Python 3.11 或更高版本，Python 3.10 无法解析全部历史分析脚本。

```text
python -m venv .venv
```

PowerShell 使用 `.venv\Scripts\Activate.ps1` 激活，bash 使用 `source .venv/bin/activate`，然后执行：

```text
python -m pip install -r requirements/verified-core-plots.txt
python -m pip install -e ".[analysis,plots,test]"
python tools/check_environment.py
```

RNA 核心只依赖 NumPy 和 SciPy。analysis 扩展包含矩阵处理、绘图和注释辅助依赖。树模型需额外执行 `python -m pip install -e ".[trees]"`。`code/requirements-baselines.txt` 和 `code/requirements-umap-lock.txt` 保留历史独立环境的版本记录，不建议直接混装。

默认外部数据目录为仓库中的 `data/`。复用本机已有数据时，在运行 Python 前设置：

```powershell
$env:HEARGRN_DATA_ROOT = 'D:\Phd\GRN\Data'
$env:HEARGRN_CELLLINE_ROOT = 'D:\Phd\GRN\DataDeep\Data'
```

Linux/macOS 对应为：

```bash
export HEARGRN_DATA_ROOT=/path/to/data
export HEARGRN_CELLLINE_ROOT=/path/to/scenicplus_cell_lines
```

第二个变量默认取数据根目录下的 `scenicplus_cell_lines`。`.env.example` 仅作说明，程序不会自动加载。可选变量 `HEARGRN_R_LIB` 指定已经安装好的 R 库。即使数据在仓库外，结果仍写入当前仓库。

`code/src/` 中部分历史程序使用相对路径，统一通过以下辅助入口运行可以正确设置工作目录：

```text
python tools/run_script.py SCRIPT_NAME.py --help
```

仅对提供 argparse 的脚本使用 `--help`。固定流程脚本被调用时可能直接执行。各程序用途见[脚本索引](SCRIPT_CATALOG.md)。

### 下载与目录整理

```text
python tools/run_script.py download_paper_data.py --plan
python tools/run_script.py download_paper_data.py --fetch beeline-networks beeline-data-v4 --extract
python tools/prepare_beeline_layout.py
```

下载器在提供校验值时检查文件，`--plan` 不下载。`--extract` 为开关，数据名称应紧跟 `--fetch`。目录整理工具复制原始表达文件，不改变表达值，将动态模拟数据的嵌套目录整理为历史程序需要的布局，并将生成网络放在 `refNetwork.csv`。遇到内容不同的已有文件会停止，不覆盖。完整来源和手工输入见[数据来源](DATA_SOURCES.zh-CN.md)。

JASPAR 下载名称为 `_pfms_meme.txt`，历史分析要求 `JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme`，核对版本后在数据根目录复制为此名称。BMMC 与 GENCODE 的 `.gz` 文件需先解压。GTF 预期名称为 `gencode.V49.annotation.gtf`，大小写敏感系统也应保留大写 V。

## 3. 使用自己的数据运行 RNA 推断

`ExpressionData.csv` 的**行是基因、列是细胞**。首列是唯一基因标识，首行是唯一细胞标识。输入应是有限的归一化表达值，命令行入口不自动执行归一化或差异表达筛选。

```csv
Gene,cell_1,cell_2,cell_3
TF1,1.2,0.5,0.8
TG1,2.1,1.3,0.7
```

上述仅说明矩阵方向。实际至少需要十个细胞，各折也应有足够观测。`tfs.txt` 每行一个由独立注释获得的 TF 名称，其余非 TF 输入基因为目标面板。新命令行入口默认使用全部传入 TF 和目标，只有显式配置 `max_real_tfs`、`max_real_targets` 时才限制范围。底层历史 `Config()` 仍保留小面板默认值，全量分析请使用新入口或各数据专用程序。

```text
python -m heargrn --input examples/toy --tfs examples/toy/tfs.txt --config configs/toy.json --output code/result/toy
python -m heargrn --input /path/to/input --tfs /path/to/tfs.txt --config /path/to/config.json --output code/result/new_dataset
```

安装后的 `heargrn` 与 `python -m heargrn` 等价。JSON 的键对应 `heargrn.pipeline.Config`，未知键会报错。`--all-genes` 可代替 `--tfs`，仅适用于少量匿名基因的合成网络，不能代替真实数据的 TF 注释。`--force` 明确允许覆盖已有输出，否则应换新目录。

| 参数 | 作用 |
| --- | --- |
| `seed`、`discovery_fraction` | 发现与证据评价的细胞拆分 |
| `modules`、`basis_dim` | 请求模块数与样条表示 |
| `screen_repeats`、`screen_fraction` | 发现集重复抽样 |
| `lambda_ratio` 与分阶段 lambda 参数 | 稀疏加性模型的惩罚强度 |
| `tau_module`、`tau_gene` | 候选纳入阈值 |
| `parent_expansion` | `screened` 或 `supported` 子候选展开规则 |
| `nested_penalty_policy` | 完整与缩减模型的惩罚规则，如 `shared_full` |
| `inference_folds`、`bootstraps` | 证据拟合折数与稳定性重复次数 |
| `evidence_budget`、`complete_mandatory_evidence` | 逻辑证据覆盖及补齐核心证据的顺序 |
| `max_gene_competitors` | 可选的发现集联合拟合 TF 上限 |

`evidence_budget` 计算逻辑证据获取次数，不代表 CPU 时间或优化器运行次数。未查询证据不能作为已经测得的零值。保留的可选校准代码用于研究，不构成当前报告结果的一般错误率保证。

| 输出 | 内容 |
| --- | --- |
| `predicted_edges.csv` | 有向 TF–靶基因得分、候选标记、状态和证据字段 |
| `summary.json` | 配置、输入规模、覆盖和可选参考指标 |
| `splits.json` | 发现集、推断集细胞索引 |
| `modules.json`、`screening.json` | 模块投影和筛选记录 |
| `evidence_details.json`、`state_events.json` | 证据计算和状态变化 |

可选 `refNetwork.csv` 使用 `Gene1,Gene2,Type` 列，在预测后用于评价。没有参考时不提供该文件。核心摘要中的历史诊断指标与论文固定前 20% 边的比较是不同评价。

## 4. 重绘保存的 benchmark

```text
python tools/prepare_frozen_benchmarks.py
python render_heargrn_paper_figures.py --benchmark-only
```

准备工具检查三份冻结表的 SHA-256，拒绝覆盖不同内容的已有结果。生成：

```text
code/paper_result/benchmark_cd4_t_activated.pdf
code/paper_result/benchmark_cd4_t_naive.pdf
code/paper_result/benchmark_gsd.pdf
code/paper_result/benchmark_hsc.pdf
code/paper_result/benchmark_dyn_cy.pdf
code/paper_result/fig_scenicplus_promoter_gm12878.pdf
code/paper_result/fig_scenicplus_promoter_hepg2.pdf
code/paper_result/fig_scenicplus_promoter_k562.pdf
```

每张图四项指标，各方法颜色统一。BEELINE 为同一家族生成拓扑下十份独立表达实现分别评价后的均值，并非抽十次评价边，每份实现使用其全部细胞。未运行的 Pando/FigR 标为 NA，不记零。冻结表为追溯保留其他指标列和历史数据，但不将它们导出为当前论文图。

## 5. 小鼠与 hESC 案例

需要 BEELINE 的 `scRNA-Seq/mHSC-E`、`mHSC-GM`、`mHSC-L`、`hESC` 表达矩阵，网络压缩包解压目录中的 `mouse-tfs.csv`、`human-tfs.csv`，以及上述命名的 JASPAR 文件。程序在发现集中筛选 TF 和差异表达目标。小鼠共享细胞 ID 不进入单条谱系的网络拟合，人类按记录的采样时间窗分组。

```text
python run_mouse_figure3_analysis.py --check
python run_mouse_figure3_analysis.py
python tools/run_script.py run_hesc_case_analysis.py --fit --refresh-enrichment
python render_hesc_figure4.py
```

小鼠入口依次拟合未完成网络、汇总证据、进行富集并生成六个子图，`--force-network` 强制重跑网络。hESC 支持 `--dry-run` 和 `--skip-enrichment`。`--refresh-enrichment` 启动富集工作流，但查询内容相同时仍复用缓存。如确实需要更新数据库查询，应先单独归档相应缓存。

案例默认结果目录为 `code/result/independent_case_full_candidates_2026-10-08/`，运行标签为 `full_input_screen64_budget1000`。候选审计保存在 `code/result/independent_case_scope_audit_2026-10-08/`。这些目录包含网络、分析表、注释缓存和图，体积较大，未随仓库发布。

只重绘时，将此前完整的这两个目录复制到新仓库 `code/result/`，并保持原表达输入可用，然后运行：

```text
python render_mouse_figure3.py
python render_hesc_figure4.py
```

分别生成 `fig3a`–`fig3f` 或 `fig4a`–`fig4f`，后缀依次为 `umap`、`tf_targets`、`tf_target_scores`、`gene_expression`、`go_bp`、`kegg`。表达热图和边得分热图表示不同量。富集采用选定目标集合及对应候选目标背景，展示的局部基因子集不一定等于富集输入。某组没有显著条目时不会补造结果。

## 6. 重算 BEELINE benchmark

先准备兼容目录布局和 JASPAR 文件，再运行：

```text
python tools/run_beeline_paper.py --dry-run
python tools/run_beeline_paper.py --trees
```

该入口读取 `configs/recorded/` 中的 30 份配置，使用兼容原流程的输出位置，并复用完整 RNA 拟合。`--families GSD`、`--repeats 1` 可缩小运行范围。`--trees` 运行 GENIE3 和 GRNBoost2，可能覆盖已有树模型边文件。需要保留旧结果时应在另一个检出目录或结果副本中重跑。

在单独安装 **CellOracle 0.20.0** 的环境中，通过辅助入口直接读取本仓库，不必再次安装 HEARGRN 包。这两个 CellOracle 适配程序也可在 Python 3.10 执行，但完整项目要求 3.11。运行：

```text
python tools/run_script.py run_celloracle_beeline_gold.py --families GSD HSC dyn-CY --repeats 1 2 3 4 5 6 7 8 9 10
```

该适配程序从 RNA 输出获得共同 TF–目标面板。匿名合成基因采用全 TF 先验，属于回归对照，不是具有 motif 证据的生物网络。切回分析环境后评分：

```text
python tools/run_script.py benchmark_beeline_expanded.py --families GSD HSC dyn-CY
```

评分检查表达文件与官方版本的哈希，以及已存在的 CellOracle 重复是否完整。完整四方法比较需准备全部十次 CellOracle 输出。方法统一到相同有向评价对，排除自环，缺失预测记零，前 20% 边界同分使用期望真阳性数。生成真值用于评价，不用于选择 TF。评分会覆盖其输出摘要，冻结表应另行保留。

## 7. BMMC 全量面板 benchmark

需要保留原元数据结构的 GSE194122 h5ad、HOCOMOCO v12、GENCODE v49、promoter capture Hi-C、hg19 到 hg38 的 chain，以及 CellOracle hg38 启动子基网。仓库不内置这些数据的替代版本，详见[数据来源](DATA_SOURCES.zh-CN.md)。

历史准备顺序为：

```text
python tools/run_script.py run_bmmc_differential_case.py
python tools/run_script.py select_bmmc_data_driven_panel.py
python tools/run_script.py prepare_bmmc_full_benchmark_inputs.py
python tools/run_script.py prepare_bmmc_data_driven_multiome.py --root result/bmmc_full_benchmark --panel-json result/bmmc_full_benchmark/full_benchmark_manifest.json
```

第一步为历史小面板实验，同时确定全量准备所复用的细胞选择。其小面板不是最终 benchmark，也会执行额外试验拟合，只有已有完整细胞选择输入时才能跳过。后续步骤获得完整 motif/表达 TF 面板及差异表达目标。

树模型适配程序需要从结构参考表读取覆盖目标名单，应先完成下文的结构参考构建。然后对准备好的每类细胞运行 RNA 和树模型，例如：

```text
python tools/run_script.py run_bmmc_full_abductgrn.py --cell-type "CD4+ T activated"
python tools/run_script.py run_bmmc_full_tree_baselines.py --cell-type "CD4+ T activated"
```

若执行历史四类评分/扩展流程，还需对 `CD4+ T naive`、`CD14+ Mono`、`Naive CD20+ B` 重复执行。论文图仅展示两类 CD4+ T。保存的 BMMC RNA 配置见 `configs/recorded/`。

在 **`code/` 目录**调用 R，使用 Pando 1.1.1、FigR 0.1.0 及其 Bioconductor 依赖：

```text
Rscript src/run_pando_bmmc.R result/bmmc_full_benchmark/CD4plus_T_activated/pando_input
Rscript src/run_figr_bmmc.R result/bmmc_full_benchmark/CD4plus_T_activated/figr_input
```

在独立 CellOracle 环境的仓库根目录执行：

```text
python tools/run_script.py run_celloracle_bmmc.py --root result/bmmc_full_benchmark --groups CD4plus_T_activated CD4plus_T_naive CD14plus_Mono Naive_CD20plus_B
```

先验位置为 `code/result/bmmc_differential_case/celloracle_hg38_promoter_prior.parquet`，需含 `peak_id`、`gene_short_name` 和 TF 指示列。请获取官方 hg38 启动子基网并保留导出来源，仓库不分发该文件，也不自动从 motif 重新生成它。

结构参考的顺序为 `extract_bmmc_data_driven_hic.py`、`build_bmmc_data_driven_reference_intervals.py`、`write_bmmc_data_driven_motifs.py`，随后进行 motif 扫描并构建标签。Python 步骤通过 `tools/run_script.py` 执行，在 `code/` 中执行：

```text
Rscript src/scan_bmmc_hic_motifs.R result/bmmc_data_driven_panel hocomoco12_selected_motifs.tsv
```

回到仓库根目录：

```text
python tools/run_script.py build_bmmc_data_driven_structural_labels.py
python tools/run_script.py score_bmmc_full_benchmark.py
python tools/run_script.py apply_bmmc_multiome_rescue.py
```

扩展读取已保存 RNA 和发现集 ATAC，使用记录的 1、0.5、0.1 权重，不重新拟合 RNA。此次仓库整理没有重跑完整数据处理、R/CellOracle 或大网络拟合。调参脚本保留供追溯，并非重绘冻结结果的必要步骤。

## 8. 细胞系 benchmark

在 `HEARGRN_CELLLINE_ROOT` 下按细胞系建立目录，提供[数据来源](DATA_SOURCES.zh-CN.md)列出的 SCENIC+ 处理矩阵和参考文件，不能直接用任意原始测序下载替代。还需要上述 CellOracle 先验和 GENCODE。

对 `GM12878`、`HepG2`、`K562` 分别按以下顺序执行：

```text
python tools/run_script.py benchmark_scenicplus_cell_lines.py prepare --cell-line GM12878
python tools/run_script.py benchmark_scenicplus_cell_lines.py reference --cell-line GM12878
python tools/run_script.py benchmark_scenicplus_cell_lines.py fit-rna --cell-line GM12878
```

`fit-rna` 同时运行 HEARGRN 和两个树模型。使用第 7 节的 R 适配程序，在该细胞系 `code/result/scenicplus_six_cell_lines/` 下的 `pando_input`、`figr_input` 运行 Pando、FigR。CellOracle 使用 `--root result/scenicplus_six_cell_lines --groups GM12878`。随后：

```text
python tools/run_script.py benchmark_scenicplus_cell_lines.py rescue --cell-line GM12878
python tools/run_script.py benchmark_scenicplus_cell_lines.py score --cell-line GM12878
```

三类均完成后：

```text
python tools/run_script.py benchmark_scenicplus_cell_lines.py summarize --cell-lines GM12878 HepG2 K562
python code/src/export_scenicplus_promoter_pdfs.py
```

`scenicplus_six_cell_lines` 为历史目录名称。默认汇总器仍支持历史六类，以上显式参数仅汇总论文三类。参考构建保留启动子和远端流程，因此虽然当前图只用启动子 ChIP 标签，历史 Hi-C 中间文件仍需要提供。可选 PowerShell 包装脚本 `code/src/run_scenicplus_six.ps1` 面向 WSL，需明确 Windows 和 WSL 的解释器设置。

## 9. 全部图与 LaTeX

确认全部评分、案例拟合、表达输入和富集缓存均已就绪后执行：

```text
python render_heargrn_paper_figures.py
```

全部子图汇总至 `code/paper_result/`。`render_heargrn_framework.py` 使用 PyMuPDF 与仓库内框架底图导出 PDF/PNG。将所需 PDF 手工复制到论文 `figures/` 即可。此仓库不修改或编译单独的 BMC 论文，使用 `fontspec` 的论文按其原设置采用 XeLaTeX。

## 10. 检查、排错与 GitHub

PowerShell 测试：

```powershell
$env:PYTHONPATH = (Resolve-Path code/src).Path
python -m unittest discover -s code/src/tests -v
```

bash 为 `PYTHONPATH=code/src python -m unittest discover -s code/src/tests -v`。

| 问题 | 处理 |
| --- | --- |
| NumPy ABI 或 `_ARRAY_API` 警告 | 新建环境并使用验证过的版本，避免基础 Anaconda 中混装 |
| 缺少候选表或案例拟合 | 执行上游步骤或复制完整历史结果目录 |
| 缺少 CellOracle/R 包 | 切换独立对照环境并安装其依赖 |
| 冻结 CSV 与已有文件不同 | 先保留已有结果或换新检出目录，不静默覆盖 |
| 富集条目变化 | 核对查询基因、背景与数据库版本缓存 |
| 找不到 `heargrn` | 在当前解释器安装 editable 包，检查 `python -m pip --version` |

实际检查范围见[验证记录](VALIDATION.md)。LINGER、GRaNIE 相关程序作为开发适配代码保留，不代表已有完整 benchmark 结果。

本目录整理为本地 Git 仓库。首次提交前自行核对：

```text
git status --short
git add .
git diff --cached --stat
git commit -m "Organize HEARGRN code and bilingual documentation"
git remote add origin https://github.com/WuMath/AbductGRN.git
git push -u origin main
```

若远程已有提交，应先 fetch 并衔接远程历史，不要强制推送覆盖原内容。`.gitignore` 已排除数据、结果、环境及缓存。此次未添加许可证，也不代替你提交或推送 GitHub。

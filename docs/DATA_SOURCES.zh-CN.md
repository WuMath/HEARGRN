# 数据来源与输入要求

[English](DATA_SOURCES.md)

本仓库不再分发原始数据和第三方参考资源。可下载资源的具体 URL、文件名、大小与已有校验值保存在 `code/src/download_paper_data.py` 中，`--plan` 只检查本地状态。以下链接标识原始来源，不表示此次整理重新检查了所有远程下载入口。

| 分析 | 来源 | 用途 |
| --- | --- | --- |
| BMMC | [GEO GSE194122](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122) | 配对 RNA/ATAC、供者和细胞注释 |
| 小鼠造血 | [GEO GSE81682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81682) | 原始测序研究 |
| 人 hESC 分化 | [GEO GSE75748](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75748) | 原始测序研究 |
| 案例表达及生成网络 | [BEELINE data v4](https://zenodo.org/records/19009603) | 整理后的案例表达、GSD/HSC/动态表达与生成真值、独立 TF 名单 |
| 血细胞结构参考 | [Javierre 接触矩阵](https://osf.io/download/63hh4/) | GRCh37 promoter capture Hi-C 接触 |
| TF motif | [HOCOMOCO v12 CORE](https://hocomoco12.autosome.org/)、[JASPAR 2026](https://jaspar.elixir.no/) | TF 注释及 motif 信息 |
| 基因组坐标 | [GENCODE v49](https://www.gencodegenes.org/human/release_49.html)、[UCSC chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz) | TSS 注释与坐标转换 |
| 细胞系 benchmark 输入 | [SCENIC+](https://doi.org/10.1038/s41592-023-01938-4) | 基于细胞系 bulk 资源处理获得的 RNA/ATAC benchmark 输入 |
| 细胞系 TF ChIP 参考 | [ENCODE](https://www.encodeproject.org/) | 原始 TF ChIP-seq 实验与峰文件 |

小鼠和 hESC 实际分析使用 BEELINE 根据上述 GEO 研究整理的表达矩阵，没有在本项目重新处理原始测序读段。GSD、HSC、dyn-CY 是具有生成网络的模拟评价数据，其真值边与模型输入分别使用。

## 本地目录

以下相对于 `HEARGRN_DATA_ROOT`：

```text
BEELINE-data/inputs/Curated/GSD/GSD-2000-1/ExpressionData.csv
BEELINE-data/inputs/Curated/GSD/GSD-2000-1/refNetwork.csv
BEELINE-data/inputs/Curated/HSC/HSC-2000-1/...
BEELINE-data/inputs/Synthetic/dyn-CY/dyn-CY-500-1/...
BEELINE-data/inputs/scRNA-Seq/mHSC-E/ExpressionData.csv
BEELINE-data/inputs/scRNA-Seq/mHSC-GM/ExpressionData.csv
BEELINE-data/inputs/scRNA-Seq/mHSC-L/ExpressionData.csv
BEELINE-data/inputs/scRNA-Seq/hESC/ExpressionData.csv
official_beeline_v4/extracted/BEELINE-data/inputs/...
official_beeline_v4/extracted/mouse-tfs.csv
official_beeline_v4/extracted/human-tfs.csv
GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad
JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme
H12CORE_meme_format.meme
gencode.V49.annotation.gtf
PCHiC_peak_matrix_cutoff5.txt.gz
hg19ToHg38.over.chain.gz
```

官方解压树用于表达哈希检查，`tools/prepare_beeline_layout.py` 创建兼容分析程序的另一目录布局，不改变表达内容。所选 benchmark 的重复编号为 1–10。

在 `HEARGRN_CELLLINE_ROOT/{GM12878,HepG2,K562}/` 中，已有适配程序预期：

```text
rna_origin.h5ad
atac_origin.h5ad
combined_chip_seq.parquet
hic_data_new.pkl
benchmark_tf_gene_network.pkl
```

这些为本项目使用的 SCENIC+ benchmark 处理数据结构，适配程序不能读取任意 h5ad 或直接替代 ENCODE 原始峰处理。需要获取原处理数据包，或按来源流程重建。本地合并峰文件没有完整逐峰 accession 对应，仅凭匹配实验清单不能确证合并文件中的每个峰来源。

`docs/data_sources/TF_ChIP_sources.csv` 包含三个展示细胞系中 24 个 TF–细胞系组合的 33 条峰文件记录，列出 ENCODE 实验与文件编号、下载页面及来源表行号。清单依据匹配的 SCENIC+ 来源表整理，保留 ENCODE 原始来源和清单整理来源两层信息。

CellOracle 官方 hg38 启动子基网需手工准备，将其原 TF 矩阵导出为 `code/result/bmmc_differential_case/celloracle_hg38_promoter_prior.parquet`，保留 `peak_id`、`gene_short_name` 和 TF 指示列。请从所安装版本对应的 CellOracle 官方资源取得。第三方软件和数据的许可不受本项目暂不添加许可证这一决定影响。

## 冻结结果与外部服务

`examples/frozen_benchmarks/manifest.json` 保存三份小型评分表的字节级校验值。表中保留历史名称与其他数据，可重绘当前八套 benchmark，但不包含原表达矩阵或所有逐边预测。

GO:BP、KEGG 富集调用 g:Profiler API，并明确保存目标背景。复现存档需保留查询基因、背景和原响应缓存。使用更新后的 API 响应属于新的注释分析，重绘历史结果时应保留原缓存。

BMMC 结构参考和启动子 ChIP 参考由已观测阳性与未标注配对构成。motif、可及性、染色质接触和结合证据含义不同，不能把未标注配对改写为实验确认的负调控。

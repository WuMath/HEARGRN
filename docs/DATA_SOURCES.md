# Data sources and input contract

[中文](DATA_SOURCES.zh-CN.md)

Raw data and third-party reference resources are not redistributed. The exact URLs, expected filenames, sizes, and available checksums for downloadable resources are encoded in `code/src/download_paper_data.py`. `--plan` reports local availability without downloading. Links below identify the original repositories rather than implying that remote availability was revalidated during packaging.

| Analysis | Source | Role |
| --- | --- | --- |
| BMMC | [GEO GSE194122](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122) | Paired RNA/ATAC matrix and donor/cell annotations |
| Mouse hematopoiesis | [GEO GSE81682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81682) | Original sequencing study |
| Human hESC differentiation | [GEO GSE75748](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75748) | Original sequencing study |
| Case matrices and generating networks | [BEELINE data v4](https://zenodo.org/records/19009603) | Processed case expression, GSD/HSC/dynamic expression and generating networks, independent TF lists |
| Blood structural reference | [Javierre contact matrix](https://osf.io/download/63hh4/) | GRCh37 promoter capture Hi-C contacts |
| TF motifs | [HOCOMOCO v12 CORE](https://hocomoco12.autosome.org/) and [JASPAR 2026](https://jaspar.elixir.no/) | TF annotations and motif information |
| Genomic coordinates | [GENCODE human release 49](https://www.gencodegenes.org/human/release_49.html), [UCSC chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz) | TSS annotation and coordinate conversion |
| Cell-line benchmark inputs | [SCENIC+](https://doi.org/10.1038/s41592-023-01938-4) | Processed RNA/ATAC benchmark inputs generated from bulk cell-line resources |
| Cell-line TF ChIP references | [ENCODE](https://www.encodeproject.org/) | Original TF ChIP-seq experiments and peak files |

The mouse/hESC analysis uses BEELINE-distributed processed matrices derived from the GEO studies, not a fresh processing of their raw sequencing reads. GSD, HSC, and dyn-CY are generating-network benchmarks. Their ground-truth edges are separate from inference inputs.

## Required local layout

Paths are relative to `HEARGRN_DATA_ROOT` unless noted:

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

The official archive tree is kept for expression-hash checks. `tools/prepare_beeline_layout.py` makes the second compatible layout, preserving expression bytes. Repeat indices run from 1 to 10 in the selected benchmark families.

Under `HEARGRN_CELLLINE_ROOT/{GM12878,HepG2,K562}/`, the existing adapter expects:

```text
rna_origin.h5ad
atac_origin.h5ad
combined_chip_seq.parquet
hic_data_new.pkl
benchmark_tf_gene_network.pkl
```

These preprocessed file schemas belong to the SCENIC+ benchmark processing used in this project. The adapter is not a general importer of arbitrary h5ad or ENCODE peak files. The original processed input bundle must be obtained or reconstructed using its source workflow. The local merged ChIP file does not preserve complete per-peak accession lineage, so a list of matching source experiments alone does not prove the exact contents of that merged file.

`docs/data_sources/TF_ChIP_sources.csv` contains 33 peak-file records for 24 TF–cell-line combinations in the three displayed cell lines, with ENCODE experiment IDs, file IDs, download-page links, and source-table row provenance. It was assembled from the matching SCENIC+ source table. Both the original ENCODE source and the provenance of the assembled list are retained.

The official CellOracle hg38 promoter base GRN is an additional manual input. Export its original TF matrix to `code/result/bmmc_differential_case/celloracle_hg38_promoter_prior.parquet`, preserving `peak_id`, `gene_short_name`, and TF indicator columns. Obtain it through the official CellOracle data distribution associated with the installed version. The software and resource licenses remain separate from this project's licensing decision.

## Frozen results and external services

`examples/frozen_benchmarks/manifest.json` records byte-level checksums for the three included small score tables. The tables preserve historical labels and additional datasets. They are sufficient for the eight current benchmark plots but do not contain raw matrices or all per-edge predictions.

GO:BP and KEGG enrichment uses the g:Profiler API with the explicitly saved target background. Saved query lists, backgrounds, and raw response caches belong with any reproducibility archive. An updated API response is a new annotation analysis. Preserve previous caches if exact historical plotting is required.

BMMC structural references and promoter ChIP references contain observed positives and unlabelled pairs. Motif, accessibility, contact, and binding evidence have distinct meanings. Do not relabel unobserved pairs as experimentally verified negative regulation.

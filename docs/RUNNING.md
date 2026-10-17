# Execution manual

[中文](RUNNING.zh-CN.md) · [Repository overview](../README.md)

## 1. Choose an execution level

| Goal | Command / section | External inputs |
| --- | --- | --- |
| Check the RNA workflow | Toy example, section 3 | None |
| Redraw eight benchmark panels | Section 4 | Included frozen scores |
| Fit a new RNA dataset | Section 3 | Normalized expression and independent TF list |
| Recompute mouse/hESC cases | Section 5 | BEELINE matrices, TF annotations, annotation API |
| Refit benchmark methods | Sections 6–8 | RNA, ATAC where applicable, priors, references, separate baseline environments |
| Redraw all manuscript panels | Section 9 | Complete case outputs and expression, plus frozen scores |

Full experiments are not run automatically during installation. Frozen scores reproduce the saved comparisons. A new fit is a new computation and can differ with dependency versions or changes between historical code snapshots. `configs/recorded/` preserves settings found in saved experiment summaries. Older summaries do not record every field now present in `Config`, so omitted fields use current defaults.

## 2. Environment and paths

All commands below start in the repository root unless explicitly stated. Use Python 3.11+. Python 3.10 cannot parse every historical analysis script.

```text
python -m venv .venv
```

Activate `.venv\Scripts\Activate.ps1` in PowerShell or `source .venv/bin/activate` in bash. Then:

```text
python -m pip install -r requirements/verified-core-plots.txt
python -m pip install -e ".[analysis,plots,test]"
python tools/check_environment.py
```

Only NumPy and SciPy are required by the RNA core. The analysis extras install matrix, plotting, and annotation helpers. Tree baselines additionally use `python -m pip install -e ".[trees]"`. Historical environment pins are retained in `code/requirements-baselines.txt` and `code/requirements-umap-lock.txt`. They describe different environments and should not be combined blindly.

The default external data directory is `data/` inside this repository. Set these variables **before** launching Python to reuse existing data:

```powershell
$env:HEARGRN_DATA_ROOT = 'D:\Phd\GRN\Data'
$env:HEARGRN_CELLLINE_ROOT = 'D:\Phd\GRN\DataDeep\Data'
```

```bash
export HEARGRN_DATA_ROOT=/path/to/data
export HEARGRN_CELLLINE_ROOT=/path/to/scenicplus_cell_lines
```

The second variable defaults to `$HEARGRN_DATA_ROOT/scenicplus_cell_lines`. `.env.example` is a reference, not an automatically loaded configuration. Optional `HEARGRN_R_LIB` points R scripts to a custom installed R library. Results are local to the repository, even when external data are used.

For scripts under `code/src/`, the helper below sets their historical working directory correctly:

```text
python tools/run_script.py SCRIPT_NAME.py --help
```

Only use `--help` for scripts that implement argparse. Historical fixed workflows can run immediately when invoked. Their purpose is indexed in [Script catalog](SCRIPT_CATALOG.md).

### Data download and preparation

```text
python tools/run_script.py download_paper_data.py --plan
python tools/run_script.py download_paper_data.py --fetch beeline-networks beeline-data-v4 --extract
python tools/prepare_beeline_layout.py
```

The downloader validates checksums when supplied and does not fetch on `--plan`. `--extract` is a flag, not a place to put a dataset name. The layout helper copies expression bytes without modification, flattens synthetic directory nesting, and places generating networks at `refNetwork.csv`. Existing different files cause an error rather than being overwritten. It needs the extracted BEELINE v4 archive. Data sources and manual inputs are listed in [Data sources](DATA_SOURCES.md).

The JASPAR downloader saves a `_pfms_meme.txt` file, whereas historical analyses expect `JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme`. Copy it to that name within the data root after checking the downloaded version. Decompress BMMC and GENCODE `.gz` files before use. The required GTF name is `gencode.V49.annotation.gtf` (capital V), including on case-sensitive systems.

## 3. RNA inference on a supplied dataset

`ExpressionData.csv` has **genes as rows and cells as columns**. Its first column contains unique gene identifiers. The first row contains unique cell identifiers. Supply finite normalized expression values. Normalization and differential-expression target selection are upstream steps and are not automatically applied by this CLI.

```csv
Gene,cell_1,cell_2,cell_3
TF1,1.2,0.5,0.8
TG1,2.1,1.3,0.7
```

This illustrates orientation only. The model requires at least ten cells and sufficient observations in each fold. Put one TF symbol per line in `tfs.txt`, using an independent annotation. Non-TF input genes form the target panel. The CLI defaults to the full supplied TF/target panel. Explicit `max_real_tfs` and `max_real_targets` in a JSON configuration can reduce it. The lower-level historical `Config()` retains small pilot defaults, so use the CLI or dataset-specific runners for full panels.

```text
python -m heargrn --input examples/toy --tfs examples/toy/tfs.txt --config configs/toy.json --output code/result/toy
python -m heargrn --input /path/to/input --tfs /path/to/tfs.txt --config /path/to/config.json --output code/result/new_dataset
```

The installed `heargrn` command is equivalent to `python -m heargrn`. JSON keys are fields of `heargrn.pipeline.Config`. Unknown keys are rejected. `--all-genes` is an alternative to `--tfs` only for small anonymous synthetic networks, not a biological TF annotation strategy. `--force` allows overwriting an existing output, otherwise use a fresh output folder.

| Setting | Role |
| --- | --- |
| `seed`, `discovery_fraction` | Reproducible cell split for discovery and evidence |
| `modules`, `basis_dim` | Requested module count and spline representation |
| `screen_repeats`, `screen_fraction` | Discovery resampling |
| `lambda_ratio`, stage-specific lambda fields | Sparse additive penalty strengths |
| `tau_module`, `tau_gene` | Candidate inclusion thresholds |
| `parent_expansion` | `screened` or `supported` child expansion rule |
| `nested_penalty_policy` | Full/reduced predictor penalty rule, e.g. `shared_full` |
| `inference_folds`, `bootstraps` | Evidence fitting and stability repeats |
| `evidence_budget`, `complete_mandatory_evidence` | Logical evidence coverage and completion ordering |
| `max_gene_competitors` | Optional discovery-stage joint-model TF cap |

`evidence_budget` counts logical evidence acquisitions, not CPU time or individual optimizer calls. Do not treat unqueried evidence as a measured zero. Optional calibration code is retained for research and is not a general error-rate guarantee for the reported analyses.

| Output | Content |
| --- | --- |
| `predicted_edges.csv` | Directed TF–target scores, candidate flags, states and evidence fields |
| `summary.json` | Configuration, panel sizes, coverage, and optional reference metrics |
| `splits.json` | Discovery/inference cell indices |
| `modules.json`, `screening.json` | Module projections and screening records |
| `evidence_details.json`, `state_events.json` | Evidence calculations and state transitions |

An optional `refNetwork.csv` uses `Gene1,Gene2,Type` columns and is read for evaluation after prediction. Omit it when no reference is available. Core summary metrics are historical diagnostics and are distinct from the manuscript's fixed top-20% comparison.

## 4. Redraw the saved benchmark comparisons

```text
python tools/prepare_frozen_benchmarks.py
python render_heargrn_paper_figures.py --benchmark-only
```

The installer verifies three frozen tables against SHA-256 hashes and refuses to overwrite different local scores. The output files are:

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

Each PDF has four metrics. Methods retain consistent colors. BEELINE rows use the mean of ten separately evaluated expression realizations with the same generating topology within each family. They are not ten draws of evaluation edges. All available cells are used within each realization. Missing Pando/FigR runs are NA, not zero. Historical tables retain additional metric columns and datasets for provenance, but these are not exported as manuscript panels.

## 5. Mouse and hESC case analyses

Required data include BEELINE `scRNA-Seq/mHSC-E`, `mHSC-GM`, `mHSC-L`, and `hESC` expression matrices, independent `mouse-tfs.csv` / `human-tfs.csv` under the extracted network archive, and the JASPAR file named above. The scripts select discovery-set TFs and differential-expression targets. Mouse shared cell IDs are excluded from the individual network fits. Human cells are grouped into the recorded sampling windows.

```text
python run_mouse_figure3_analysis.py --check
python run_mouse_figure3_analysis.py
python tools/run_script.py run_hesc_case_analysis.py --fit --refresh-enrichment
python render_hesc_figure4.py
```

The mouse runner fits missing networks, summarizes evidence, computes enrichment, and draws all six panels. `--force-network` reruns mouse networks. The hESC runner supports `--dry-run` and `--skip-enrichment`. `--refresh-enrichment` requests the enrichment workflow, which still reuses identical query caches. Archive the cache deliberately if a truly fresh database query is required.

Default case results use `code/result/independent_case_full_candidates_2026-10-08/` and tag `full_input_screen64_budget1000`. Candidate audits use `code/result/independent_case_scope_audit_2026-10-08/`. Outputs include network CSVs, analysis tables, annotation caches, and figures. Large result directories are not included in this repository.

To redraw existing results, copy these two complete directories from an earlier run into `code/result/`, keep the original expression inputs available, then run:

```text
python render_mouse_figure3.py
python render_hesc_figure4.py
```

Each case produces `fig3a`–`fig3f` or `fig4a`–`fig4f` with suffixes `umap`, `tf_targets`, `tf_target_scores`, `gene_expression`, `go_bp`, and `kegg`. Gene expression and edge score heatmaps represent different quantities. Enrichment uses the selected target set and the corresponding candidate target background. A panel's displayed gene subset is not necessarily the enrichment input. A group without significant terms is not assigned invented enrichment results.

## 6. Recompute the BEELINE benchmark

Prepare the normalized directory layout and JASPAR file first. Then:

```text
python tools/run_beeline_paper.py --dry-run
python tools/run_beeline_paper.py --trees
```

The helper uses the 30 recorded configurations in `configs/recorded/`. It writes the original compatible result paths and reuses completed RNA fits. `--families GSD` and `--repeats 1` select a smaller run. `--trees` additionally runs GENIE3 and GRNBoost2 and can overwrite their existing edge files. Use a separate checkout/results copy for a new comparison when preserving saved runs.

Use a separate environment with **CellOracle 0.20.0**. The script helper directly loads this checkout, so installing the HEARGRN package in that environment is unnecessary. The two CellOracle adapters can also run under Python 3.10, although the complete project requires 3.11. Then run:

```text
python tools/run_script.py run_celloracle_beeline_gold.py --families GSD HSC dyn-CY --repeats 1 2 3 4 5 6 7 8 9 10
```

This adapter uses the shared TF–target panel from the RNA outputs. For the anonymous simulated genes it is a regression baseline with an all-TF prior, not a motif-supported biological network. Switch back to the analysis environment to score:

```text
python tools/run_script.py benchmark_beeline_expanded.py --families GSD HSC dyn-CY
```

Scoring checks official expression hashes and completeness of any CellOracle repeats present. Supply all ten CellOracle repeats to obtain the full four-method comparison. It aligns every method to the same directed pairs, excludes self-pairs, includes missing predictions as zero, and computes expected true positives across ties at the top-20% boundary. Network truth is used for scoring, not TF selection. The score script overwrites its result summary, so preserve frozen tables separately.

## 7. BMMC full-panel benchmark

This workflow requires the processed GSE194122 h5ad with the original metadata schema, HOCOMOCO v12 motifs, GENCODE v49, promoter capture Hi-C contacts, hg19-to-hg38 chain, and CellOracle's hg38 promoter base GRN. There is no bundled replacement for these inputs. See [Data sources](DATA_SOURCES.md).

The historical preparation order is:

```text
python tools/run_script.py run_bmmc_differential_case.py
python tools/run_script.py select_bmmc_data_driven_panel.py
python tools/run_script.py prepare_bmmc_full_benchmark_inputs.py
python tools/run_script.py prepare_bmmc_data_driven_multiome.py --root result/bmmc_full_benchmark --panel-json result/bmmc_full_benchmark/full_benchmark_manifest.json
```

The first script is a historical pilot that also establishes the cell selections reused by the full-panel preparation. Its small gene panel is not the final benchmark. It performs extra pilot fits, so skip it only when its complete cell-selection inputs are already available. Subsequent preparation derives the full motif/expression TF panel and differential-expression targets.

Before the tree adapter, complete the structural-reference construction described below. It reads the covered target list from that reference table. Then run the RNA and tree adapters for each prepared cell type, for example:

```text
python tools/run_script.py run_bmmc_full_abductgrn.py --cell-type "CD4+ T activated"
python tools/run_script.py run_bmmc_full_tree_baselines.py --cell-type "CD4+ T activated"
```

Repeat for `CD4+ T naive`, `CD14+ Mono`, and `Naive CD20+ B` when executing the historical four-type scoring/extension pipeline. The paper figures retain only the two CD4+ T cell types. The saved BMMC configurations in `configs/recorded/` document the final RNA settings.

Run R commands **from `code/`**, using installed Pando 1.1.1 or FigR 0.1.0 and their required Bioconductor packages:

```text
Rscript src/run_pando_bmmc.R result/bmmc_full_benchmark/CD4plus_T_activated/pando_input
Rscript src/run_figr_bmmc.R result/bmmc_full_benchmark/CD4plus_T_activated/figr_input
```

In the isolated CellOracle environment, from the repository root:

```text
python tools/run_script.py run_celloracle_bmmc.py --root result/bmmc_full_benchmark --groups CD4plus_T_activated CD4plus_T_naive CD14plus_Mono Naive_CD20plus_B
```

The required prior is `code/result/bmmc_differential_case/celloracle_hg38_promoter_prior.parquet`. It must retain `peak_id`, `gene_short_name`, and TF indicator columns. Obtain the official CellOracle hg38 promoter base GRN and preserve its provenance when exporting this table. This repository does not redistribute the prior or automatically reconstruct it from motifs.

Reference-building order is `extract_bmmc_data_driven_hic.py`, `build_bmmc_data_driven_reference_intervals.py`, `write_bmmc_data_driven_motifs.py`, then the motif scan and label construction. Run the Python scripts through `tools/run_script.py`. From `code/`, run:

```text
Rscript src/scan_bmmc_hic_motifs.R result/bmmc_data_driven_panel hocomoco12_selected_motifs.tsv
```

Then:

```text
python tools/run_script.py build_bmmc_data_driven_structural_labels.py
python tools/run_script.py score_bmmc_full_benchmark.py
python tools/run_script.py apply_bmmc_multiome_rescue.py
```

The extension consumes saved RNA scores and discovery ATAC with recorded weights 1, 0.5, and 0.1. It does not refit the RNA model. Full data processing, R/CellOracle execution, and large-network refitting were not repeated during repository packaging. Development tuning scripts are retained as provenance, not required steps for reproducing frozen results.

## 8. Cell-line benchmark

Under `HEARGRN_CELLLINE_ROOT`, provide one folder per cell line with the processed SCENIC+ benchmark RNA/ATAC matrices and reference files described in [Data sources](DATA_SOURCES.md). These are not interchangeable with arbitrary raw sequencing downloads. The pipeline also requires the CellOracle prior and GENCODE inputs above.

For each of `GM12878`, `HepG2`, and `K562`, use this order:

```text
python tools/run_script.py benchmark_scenicplus_cell_lines.py prepare --cell-line GM12878
python tools/run_script.py benchmark_scenicplus_cell_lines.py reference --cell-line GM12878
python tools/run_script.py benchmark_scenicplus_cell_lines.py fit-rna --cell-line GM12878
```

`fit-rna` runs HEARGRN and both tree methods. Run Pando/FigR on that cell line's `pando_input` / `figr_input` directories under `code/result/scenicplus_six_cell_lines/`, using the same R adapters as section 7. Run CellOracle with `--root result/scenicplus_six_cell_lines --groups GM12878`. Then:

```text
python tools/run_script.py benchmark_scenicplus_cell_lines.py rescue --cell-line GM12878
python tools/run_script.py benchmark_scenicplus_cell_lines.py score --cell-line GM12878
```

After all three complete:

```text
python tools/run_script.py benchmark_scenicplus_cell_lines.py summarize --cell-lines GM12878 HepG2 K562
python code/src/export_scenicplus_promoter_pdfs.py
```

The directory name `scenicplus_six_cell_lines` is historical. The default summarizer still supports all six historical cell lines, while the explicit option above combines only the three manuscript cell lines. Reference preparation retains promoter and distal reference construction, so the legacy Hi-C intermediate remains required even though current plots use only promoter ChIP labels. The WSL PowerShell wrapper in `code/src/run_scenicplus_six.ps1` is optional and requires explicit Windows and WSL interpreter settings.

## 9. All figures and LaTeX

After all required scores, case fits, expression inputs, and enrichment caches exist:

```text
python render_heargrn_paper_figures.py
```

All collected panels go to `code/paper_result/`. `render_heargrn_framework.py` uses PyMuPDF and the included framework layout to export the framework PDF/PNG. Copy desired PDFs to the manuscript's `figures/` directory manually. This repository does not rewrite or compile the separate BMC manuscripts. Use the manuscript's own XeLaTeX settings when it loads `fontspec`.

## 10. Validation, troubleshooting, and GitHub

PowerShell tests:

```powershell
$env:PYTHONPATH = (Resolve-Path code/src).Path
python -m unittest discover -s code/src/tests -v
```

In bash: `PYTHONPATH=code/src python -m unittest discover -s code/src/tests -v`.

| Problem | Action |
| --- | --- |
| NumPy ABI / `_ARRAY_API` warning | Use a fresh environment with the validated dependency pins, not the base Anaconda environment |
| Missing gene table / case fit | Run the upstream preparation or copy the complete saved result directories |
| Missing CellOracle / R package | Switch to the separate baseline environment and install its dependencies |
| Different frozen CSV already exists | Preserve it elsewhere or use a fresh checkout, do not silently overwrite |
| Different enrichment terms | Compare query/background lists and annotation-version cache |
| `ModuleNotFoundError: heargrn` | Install editable in the active interpreter, then check `python -m pip --version` |

See [Validation record](VALIDATION.md) for what was actually checked. LINGER and GRaNIE adapters are retained as development work, not completed benchmark results.

The directory is prepared as a local Git repository. Inspect before your own first commit:

```text
git status --short
git add .
git diff --cached --stat
git commit -m "Organize HEARGRN code and bilingual documentation"
git remote add origin https://github.com/WuMath/AbductGRN.git
git push -u origin main
```

If the remote already contains commits, fetch and reconcile its history before pushing. Do not force-push over existing work. `.gitignore` excludes data, results, environments, and caches. No license is added, and no commit or push is performed by the packaging task.

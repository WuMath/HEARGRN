# HEARGRN

[中文说明](README.zh-CN.md) | [Execution manual](docs/RUNNING.md) | [中文执行手册](docs/RUNNING.zh-CN.md)

HEARGRN infers candidate transcription factor (TF)–target gene networks from expression data. Its RNA workflow combines coexpression modules, repeated sparse additive fitting, separate cells for candidate discovery and evidence evaluation, and explicit candidate evidence states. An optional postprocessing workflow uses TF binding motifs and paired chromatin accessibility data to extend and rank candidates.

This repository contains the research implementation, benchmark adapters, case analyses, and manuscript figure scripts. It includes small frozen benchmark tables for redrawing the reported comparisons. Raw sequencing data, large fitted network files, software environments, and manuscript sources are not bundled.

## Quick start

Use Python **3.11** or later. Run from the repository root in PowerShell, bash, or another terminal. A separate environment is recommended.

```text
python -m venv .venv
```

Activate with `.venv\Scripts\Activate.ps1` on Windows or `source .venv/bin/activate` on Linux/macOS, then run:

```text
python -m pip install -e ".[analysis,plots,test]"
python tools/check_environment.py
python -m heargrn --input examples/toy --tfs examples/toy/tfs.txt --config configs/toy.json --output code/result/toy
```

The toy data are artificial and test execution only. The output directory contains `predicted_edges.csv`, model metadata, split indices, and evidence records. An existing nonempty output requires an explicit `--force` or a new destination.

## Redraw the benchmark figures

```text
python tools/prepare_frozen_benchmarks.py
python render_heargrn_paper_figures.py --benchmark-only
```

Eight PDFs are written to **`code/paper_result/`**: two CD4+ T cell datasets, three BEELINE generating networks, and three cell lines. These commands redraw saved scores without retraining methods or changing metrics. The figures show Precision, Recall, F1, and F0.1 using the top 20% of scored evaluation pairs. Pando and FigR retain NA positions for the BEELINE datasets without paired ATAC. No AUROC panels are exported.

## Run the case analyses

After installing the external inputs described in the manual:

```text
python run_mouse_figure3_analysis.py --check
python run_mouse_figure3_analysis.py
python tools/run_script.py run_hesc_case_analysis.py --fit --refresh-enrichment
python render_hesc_figure4.py
```

Each case exports six individual PDFs to `code/paper_result/`. Existing complete fits are reused. Fresh GO/KEGG enrichment requires internet access and can change as annotation databases are updated. See the manual for cached redraws and full input requirements.

## Repository map

| Path | Purpose |
| --- | --- |
| `code/src/heargrn/` | RNA model, configuration, portable paths, command-line entry point |
| `code/src/abductgrn/` | Compatibility imports for the previous model name |
| `code/src/` | Data preparation, baseline adapters, scoring, analyses, plotting, historical development scripts |
| `configs/` | Toy configuration and recorded experiment settings |
| `examples/` | Artificial example and checksum-protected frozen score tables |
| `tools/` | Environment checks and execution helpers |
| `docs/` | Bilingual manuals, data provenance, script index, packaging and validation records |
| `code/paper_result/` | Generated publication panels, excluded from Git |

The current display name is **HEARGRN**. Historical filenames and immutable score tables can contain `AbductGRN`. They are retained for reproducibility and mapped to HEARGRN by the plotting scripts. The current repository URL also retains that name.

## Reproducibility and interpretation

The RNA scores quantify predictive and resampling evidence. A `Supported` state is an operational criterion, not proof of direct TF binding or a calibrated causal probability. Cell-level splitting does not imply donor-independent validation. The BMMC multiomics extension was selected on development structural references. Those comparisons measure reference agreement and should be interpreted with that development history. The cell-line comparison uses processed SCENIC+ benchmark inputs and promoter ChIP references. Unlabelled reference pairs are not experimentally established negative edges.

The distributed core is unchanged from the source snapshot. Packaging adjusts paths, exports, and entry points. Plotting no longer requires HEARGRN to rank first. Frozen score values are unchanged. Full retraining and historical score redrawing are distinct workflows, with their verification status documented in [Validation](docs/VALIDATION.md).

## Citation and availability

Software citation metadata are provided in `CITATION.cff`. The repository is intended for [WuMath/AbductGRN](https://github.com/WuMath/AbductGRN). This local package has not been pushed automatically.

**No license is granted in this release.** A license file is intentionally omitted at the authors' request. Availability of source code does not itself grant reuse or redistribution rights. External datasets and dependencies retain their own terms.

# Script catalog / 脚本索引

Current entry points are documented in the bilingual manuals. / 当前入口见中英文执行手册。

Historical development and tuning programs are retained for provenance. Their presence does not mean all experiments were completed or are part of the final paper. / 历史开发与调参程序保留供追溯，不代表所有实验均已完成或纳入论文。

Do not invoke fixed workflow scripts merely to inspect them. Read the source first. / 固定流程脚本可能立即执行，请先阅读源码。

| File / 文件 | Purpose from source / 源码用途 |
| --- | --- |
| [code/src/abductgrn/__init__.py](../code/src/abductgrn/__init__.py) | Backward-compatible import path for HEARGRN. |
| [code/src/abductgrn/multiome_rescue.py](../code/src/abductgrn/multiome_rescue.py) | Backward-compatible import path for HEARGRN. |
| [code/src/abductgrn/pipeline.py](../code/src/abductgrn/pipeline.py) | Backward-compatible import path for HEARGRN. |
| [code/src/abductgrn/promoter_prior.py](../code/src/abductgrn/promoter_prior.py) | Backward-compatible import path for HEARGRN. |
| [code/src/analyze_abduct_budget_prefix.py](../code/src/analyze_abduct_budget_prefix.py) | Retrospective diagnostic of AbductGRN ranking at spent evidence budgets. |
| [code/src/analyze_bmmc_edge_differences.py](../code/src/analyze_bmmc_edge_differences.py) | Check whether score-specific edges are also RNA-association-specific in held-out donors. |
| [code/src/analyze_case_method_signatures.py](../code/src/analyze_case_method_signatures.py) | Audit case-study evidence funnels and cross-context comparability. |
| [code/src/analyze_case_reference_programs.py](../code/src/analyze_case_reference_programs.py) | Descriptive TF-program analyses inspired by published GRN case studies. |
| [code/src/analyze_case_regulons.py](../code/src/analyze_case_regulons.py) | TF target-count and GO/KEGG analysis for non-BMMC case networks. |
| [code/src/analyze_full_case_enrichment.py](../code/src/analyze_full_case_enrichment.py) | Exploratory GO:BP/KEGG of full-input case GRN Supported targets. |
| [code/src/analyze_gsd_case.py](../code/src/analyze_gsd_case.py) | Descriptive GSD case study; does not train or evaluate AbductGRN. |
| [code/src/apply_bmmc_multiome_rescue.py](../code/src/apply_bmmc_multiome_rescue.py) | Apply fixed RNA + motif + discovery-ATAC candidate rescue to four BMMC fits. |
| [code/src/apply_bmmc_promoter_prior.py](../code/src/apply_bmmc_promoter_prior.py) | Create a separate AbductGRN + promoter motif variant for four BMMC contexts. |
| [code/src/apply_gm12878_multiome_rescue.py](../code/src/apply_gm12878_multiome_rescue.py) | Apply the project's fixed motif and discovery-ATAC rescue to GM12878. |
| [code/src/audit_beeline_metric_discrepancy.py](../code/src/audit_beeline_metric_discrepancy.py) | Independently verify fixed-budget and AUROC metrics for the displayed BEELINE networks. |
| [code/src/audit_bmmc_tf_expression.py](../code/src/audit_bmmc_tf_expression.py) | Record TF RNA detection in the two BMMC evaluation donors. |
| [code/src/audit_case_candidate_scope.py](../code/src/audit_case_candidate_scope.py) | Audit full candidate scope in the two independent RNA case studies. |
| [code/src/audit_predictive_calibration.py](../code/src/audit_predictive_calibration.py) | Null simulation for the held-out predictive utility test, with fixed TF family. |
| [code/src/audit_reference_coverage.py](../code/src/audit_reference_coverage.py) | Measure reference coverage before and after fixed feature selection. |
| [code/src/audit_shared_penalty_bmmc.py](../code/src/audit_shared_penalty_bmmc.py) | Development-only audit of common penalty in nested predictive gain fits. |
| [code/src/benchmark_beeline_complete_truth.py](../code/src/benchmark_beeline_complete_truth.py) | Re-score frozen BEELINE GSD/HSC predictions against complete simulation truth. |
| [code/src/benchmark_beeline_expanded.py](../code/src/benchmark_beeline_expanded.py) | Score ten BEELINE generating-network families with a fixed top-20% budget. |
| [code/src/benchmark_gm12878.py](../code/src/benchmark_gm12878.py) | Matched RNA pilot on the supplied GM12878 simulated data. |
| [code/src/benchmark_scenicplus_cell_lines.py](../code/src/benchmark_scenicplus_cell_lines.py) | Reproducible small-panel SCENIC+ cell-line benchmark. |
| [code/src/bootstrap_bmmc_multiome_vs_celloracle.py](../code/src/bootstrap_bmmc_multiome_vs_celloracle.py) | Target-gene cluster bootstrap for the held-out structural-reference score gap. |
| [code/src/build_benchmark_supplement.py](../code/src/build_benchmark_supplement.py) | Build the supplement using only each method's top-20% ranked edges. |
| [code/src/build_bmmc_cd16_structural_reference.py](../code/src/build_bmmc_cd16_structural_reference.py) | Exploratory Mon pCHi-C reference for CD16+ monocytes; subtype mismatch. |
| [code/src/build_bmmc_cd8_structural_reference.py](../code/src/build_bmmc_cd8_structural_reference.py) | Build the pre-specified CD8 structural-reference intervals after locking parameters. |
| [code/src/build_bmmc_data_driven_reference_intervals.py](../code/src/build_bmmc_data_driven_reference_intervals.py) | Lift external pCHi-C contacts and intersect held-out-donor ATAC peaks. |
| [code/src/build_bmmc_data_driven_structural_labels.py](../code/src/build_bmmc_data_driven_structural_labels.py) | Join TF motifs to accessible distal pCHi-C peaks for a PU edge reference. |
| [code/src/build_bmmc_ery_structural_reference.py](../code/src/build_bmmc_ery_structural_reference.py) | Build Ery pCHi-C structural reference only after score selection is locked. |
| [code/src/build_bmmc_proery_structural_reference.py](../code/src/build_bmmc_proery_structural_reference.py) | Build EP contact reference after ranking weights were locked. |
| [code/src/build_bmmc_transitional_structural_reference.py](../code/src/build_bmmc_transitional_structural_reference.py) | Build reserved transitional B reference after new-rule parameters are locked. |
| [code/src/build_current_method_score_table.py](../code/src/build_current_method_score_table.py) | Collect comparable structural-reference scores with explicit run variants. |
| [code/src/case_study_non_bmmc.py](../code/src/case_study_non_bmmc.py) | Reproducible descriptive GRN cases on BEELINE real expression data. |
| [code/src/compare_beeline_versions.py](../code/src/compare_beeline_versions.py) | Check whether experimental files used from old BEELINE layout match v4 bytewise. |
| [code/src/diagnose_bmmc_module_count.py](../code/src/diagnose_bmmc_module_count.py) | D-only split-half stability and reconstruction for module counts. |
| [code/src/download_paper_data.py](../code/src/download_paper_data.py) | Download pinned AbductGRN input and evaluation files. |
| [code/src/evaluate_abduct_full_variant.py](../code/src/evaluate_abduct_full_variant.py) | Compare a separately fitted AbductGRN variant with frozen full benchmarks. |
| [code/src/evaluate_bmmc.py](../code/src/evaluate_bmmc.py) | Descriptive ranking against held-out-donor promoter accessibility association. |
| [code/src/evaluate_bmmc_cd16_locked.py](../code/src/evaluate_bmmc_cd16_locked.py) | Exploratory locked score transfer against approximate Mon reference. |
| [code/src/evaluate_bmmc_cd8_locked.py](../code/src/evaluate_bmmc_cd8_locked.py) | One-time CD8 holdout check of the locked AbductGRN parameter choice. |
| [code/src/evaluate_bmmc_ery_locked.py](../code/src/evaluate_bmmc_ery_locked.py) | Evaluate locked score model on reserved Erythroblast structural labels. |
| [code/src/evaluate_bmmc_expressed_reference.py](../code/src/evaluate_bmmc_expressed_reference.py) | Sensitivity analysis excluding TFs with <10% RNA detection in either held-out donor. |
| [code/src/evaluate_bmmc_expression_priors.py](../code/src/evaluate_bmmc_expression_priors.py) | Development diagnostic: D-only expression ranks for frozen BMMC candidate sets. |
| [code/src/evaluate_bmmc_motif_hic_reference.py](../code/src/evaluate_bmmc_motif_hic_reference.py) | Benchmark fixed BMMC TF-target scores against positive-unlabeled structural references. |
| [code/src/evaluate_bmmc_motif_specificity.py](../code/src/evaluate_bmmc_motif_specificity.py) | Bounded, label-free motif specificity and ATAC-weight ablation. |
| [code/src/evaluate_bmmc_multimodal_benchmark.py](../code/src/evaluate_bmmc_multimodal_benchmark.py) | Evaluate matched BMMC networks against held-out donor promoter ATAC associations. |
| [code/src/evaluate_bmmc_prior_rescue.py](../code/src/evaluate_bmmc_prior_rescue.py) | Rescue motif-supported edges excluded by RNA module screening. |
| [code/src/evaluate_bmmc_proery_locked.py](../code/src/evaluate_bmmc_proery_locked.py) | Evaluate locked ranking on the declared Proerythroblast fallback. |
| [code/src/evaluate_bmmc_promoter_accessibility.py](../code/src/evaluate_bmmc_promoter_accessibility.py) | Training-donor ATAC promoter openness as a motif-prior modifier. |
| [code/src/evaluate_bmmc_promoter_prior.py](../code/src/evaluate_bmmc_promoter_prior.py) | Exploratory promoter-motif prior ranking on frozen BMMC GRN predictions. |
| [code/src/evaluate_bmmc_ridge_prior.py](../code/src/evaluate_bmmc_ridge_prior.py) | D-only multivariable ridge edge scores; exploratory frozen-panel diagnostic. |
| [code/src/evaluate_bmmc_transitional_locked.py](../code/src/evaluate_bmmc_transitional_locked.py) | Evaluate locked new-rule model on reserved transitional B structural labels. |
| [code/src/evaluate_external.py](../code/src/evaluate_external.py) | Evaluate a locked RNA prediction table against an independent partial ChIP reference. |
| [code/src/evaluate_gold_grn_classification.py](../code/src/evaluate_gold_grn_classification.py) | Complete-label BEELINE BoolODE classification benchmark. |
| [code/src/evaluate_perturbation.py](../code/src/evaluate_perturbation.py) | Evaluate locked GRN scores against disjoint-control perturbation responses. |
| [code/src/evaluate_sergio_gold_classification.py](../code/src/evaluate_sergio_gold_classification.py) | Evaluate completed SERGIO 100G fixed-panel network predictions. |
| [code/src/evaluate_split_reproducibility.py](../code/src/evaluate_split_reproducibility.py) | Dictys-inspired disjoint-cell network reproducibility diagnostic. |
| [code/src/export_hesc_paper_panels.py](../code/src/export_hesc_paper_panels.py) | Generate and export the six hESC manuscript subfigures as separate PDFs. |
| [code/src/export_scenicplus_promoter_pdfs.py](../code/src/export_scenicplus_promoter_pdfs.py) | Export one four-metric promoter ChIP benchmark PDF per cell line. |
| [code/src/extract_bmmc_data_driven_hic.py](../code/src/extract_bmmc_data_driven_hic.py) | Extract cell-type-matched distal pCHi-C contacts for selected BMMC targets. |
| [code/src/heargrn/__init__.py](../code/src/heargrn/__init__.py) | Auditable, RNA-only experimental implementation of HEARGRN. |
| [code/src/heargrn/__main__.py](../code/src/heargrn/__main__.py) | Run the RNA core on a supplied gene-by-cell expression matrix. |
| [code/src/heargrn/multiome_rescue.py](../code/src/heargrn/multiome_rescue.py) | Motif-supported candidate rescue with discovery-only promoter ATAC. |
| [code/src/heargrn/paths.py](../code/src/heargrn/paths.py) | Portable data locations. Set environment variables before starting Python. |
| [code/src/heargrn/pipeline.py](../code/src/heargrn/pipeline.py) | Five-stage exploratory HEARGRN pipeline for small BEELINE networks. |
| [code/src/heargrn/promoter_prior.py](../code/src/heargrn/promoter_prior.py) | Optional promoter motif prior for ranking an already inferred GRN. |
| [code/src/inspect_bmmc_hic.py](../code/src/inspect_bmmc_hic.py) | Inspect public Javierre 2016 pCHi-C coverage of the fixed BMMC panel. |
| [code/src/inspect_local_data.py](../code/src/inspect_local_data.py) | Read-only inventory for the local AbductGRN data directory. |
| [code/src/make_bmmc_data_driven_benchmark_panel.py](../code/src/make_bmmc_data_driven_benchmark_panel.py) | Set a tractable benchmark panel from fitting-donor features only. |
| [code/src/mouse_figure3_palette.py](../code/src/mouse_figure3_palette.py) | Shared blue–near-white–red palette for manuscript Figure 3. |
| [code/src/plot_bmmc_differential_case.py](../code/src/plot_bmmc_differential_case.py) | Publication-oriented descriptive BMMC context-specific GRN figures. |
| [code/src/plot_bmmc_differential_umap.py](../code/src/plot_bmmc_differential_umap.py) | Four-context BMMC UMAP: fit on model-input donors, project held-out donors. |
| [code/src/plot_bmmc_motif_hic_benchmark.py](../code/src/plot_bmmc_motif_hic_benchmark.py) | Publication-style heatmaps of the strict BMMC structural-reference comparison. |
| [code/src/plot_case_biological_findings.py](../code/src/plot_case_biological_findings.py) | Render focused, descriptive biological summaries from frozen case outputs. |
| [code/src/plot_case_method_evidence.py](../code/src/plot_case_method_evidence.py) | Render audit plots from frozen independent-case RNA outputs. |
| [code/src/plot_case_reference_composite.py](../code/src/plot_case_reference_composite.py) | Plot fixed TF target-set activity and expression profiles from case audits. |
| [code/src/plot_case_umaps.py](../code/src/plot_case_umaps.py) | Descriptive UMAPs for the BMMC and K562 case analyses. |
| [code/src/plot_experiments.py](../code/src/plot_experiments.py) | Create static diagnostic figures from saved, unmodified experiment summaries. |
| [code/src/plot_final_five_benchmarks.py](../code/src/plot_final_five_benchmarks.py) | Plot the five benchmark datasets retained in the manuscript. |
| [code/src/plot_followup.py](../code/src/plot_followup.py) | Publication-style diagnostic panels from completed follow-up JSON outputs. |
| [code/src/plot_hesc_specificity_matrices.py](../code/src/plot_hesc_specificity_matrices.py) | hESC counterpart of the mouse TF–target and expression panels. |
| [code/src/plot_mouse_specificity_matrices.py](../code/src/plot_mouse_specificity_matrices.py) | Case-study expression and scored-edge specificity matrices. |
| [code/src/plot_paper_style_sensitivity.py](../code/src/plot_paper_style_sensitivity.py) | Publication-style descriptive plots for the exploratory sensitivity study. |
| [code/src/plot_scenicplus_promoter_benchmark.py](../code/src/plot_scenicplus_promoter_benchmark.py) | Plot the three promoter ChIP benchmarks with one HEARGRN variant. |
| [code/src/prepare_bmmc_case.py](../code/src/prepare_bmmc_case.py) | Donor-held-out BMMC RNA/ATAC case study (descriptive cross-modal check). |
| [code/src/prepare_bmmc_cd16_exploratory.py](../code/src/prepare_bmmc_cd16_exploratory.py) | Exploratory CD16+ monocyte transfer check with external Mon contacts. |
| [code/src/prepare_bmmc_cd16_multiome.py](../code/src/prepare_bmmc_cd16_multiome.py) | Matched RNA/ATAC inputs for exploratory CD16+ monocyte comparators. |
| [code/src/prepare_bmmc_cd8_holdout.py](../code/src/prepare_bmmc_cd8_holdout.py) | Create a new CD8 T BMMC context, reserved from prior parameter development. |
| [code/src/prepare_bmmc_cd8_multiome.py](../code/src/prepare_bmmc_cd8_multiome.py) | Export reserved CD8 training RNA/ATAC in the same format as prior baselines. |
| [code/src/prepare_bmmc_data_driven_benchmark_inputs.py](../code/src/prepare_bmmc_data_driven_benchmark_inputs.py) | Export the original fitting cells with the data-selected benchmark genes. |
| [code/src/prepare_bmmc_data_driven_multiome.py](../code/src/prepare_bmmc_data_driven_multiome.py) | Export matched RNA/ATAC counts for multiome baselines on the new panel. |
| [code/src/prepare_bmmc_ery_holdout.py](../code/src/prepare_bmmc_ery_holdout.py) | Reserve Erythroblast cells and Ery pCHi-C for score-model validation. |
| [code/src/prepare_bmmc_ery_multiome.py](../code/src/prepare_bmmc_ery_multiome.py) | Matched Erythroblast RNA/ATAC input for multimodal comparators. |
| [code/src/prepare_bmmc_full_benchmark_inputs.py](../code/src/prepare_bmmc_full_benchmark_inputs.py) | Prepare the full motif-expressed TF x DE-target BMMC RNA benchmark. |
| [code/src/prepare_bmmc_heldout_hic_peaks.py](../code/src/prepare_bmmc_heldout_hic_peaks.py) | Intersect external pCHi-C PIRs with ATAC peaks accessible in both held-out donors. |
| [code/src/prepare_bmmc_motif_hic_reference.py](../code/src/prepare_bmmc_motif_hic_reference.py) | Lift independent Javierre pCHi-C PIRs and select HOCOMOCO motifs. |
| [code/src/prepare_bmmc_proery_holdout.py](../code/src/prepare_bmmc_proery_holdout.py) | Predeclared coverage fallback: Proerythroblast with EP pCHi-C. |
| [code/src/prepare_bmmc_proery_multiome.py](../code/src/prepare_bmmc_proery_multiome.py) | Matched fallback RNA/ATAC input. |
| [code/src/prepare_bmmc_transitional_holdout.py](../code/src/prepare_bmmc_transitional_holdout.py) | Reserve transitional B cells and tB pCHi-C before model selection. |
| [code/src/prepare_bmmc_transitional_multiome.py](../code/src/prepare_bmmc_transitional_multiome.py) | Prepare matched RNA/ATAC baseline inputs for reserved transitional B cells. |
| [code/src/prepare_dixit_validation.py](../code/src/prepare_dixit_validation.py) | Create disjoint K562 control input and perturbation-response evaluation table. |
| [code/src/prepare_figr_bmmc.py](../code/src/prepare_figr_bmmc.py) | Export genome-wide ATAC peaks required by FigR's background matching. |
| [code/src/prepare_gm12878_figr.py](../code/src/prepare_gm12878_figr.py) | Export all GM12878 ATAC peaks for the project's FigR runner. |
| [code/src/prepare_gm12878_pando.py](../code/src/prepare_gm12878_pando.py) | Export matched raw RNA and cis ATAC peaks for the GM12878 Pando runner. |
| [code/src/prepare_linger_bmmc_inputs.py](../code/src/prepare_linger_bmmc_inputs.py) | Export paired raw-count BMMC inputs for the official LINGER workflow. |
| [code/src/prepare_pando_bmmc.py](../code/src/prepare_pando_bmmc.py) | Export the matched BMMC RNA/ATAC training cells for a direct Pando run. |
| [code/src/prepare_sergio_truth_benchmark.py](../code/src/prepare_sergio_truth_benchmark.py) | Convert official SERGIO 100-gene DS1 simulated RNA and generating GRN. |
| [code/src/probe_bmmc_types.py](../code/src/probe_bmmc_types.py) |  |
| [code/src/profile_full_case_screen.py](../code/src/profile_full_case_screen.py) | Time one full-predictor spline fit and a small-predictor fit on hESC discovery cells. |
| [code/src/reevaluate_real_beeline.py](../code/src/reevaluate_real_beeline.py) | Reevaluate locked real-data predictions after gene-symbol case normalization. |
| [code/src/render_full_case_umaps.py](../code/src/render_full_case_umaps.py) | Render title-free single-panel UMAP PDFs for the two full-input case figures. |
| [code/src/report_bmmc_per_cell_fbeta.py](../code/src/report_bmmc_per_cell_fbeta.py) | Report F1 and F0.1 separately for each BMMC cell type. |
| [code/src/run_all_case_full_candidates.py](../code/src/run_all_case_full_candidates.py) | Resume-safe six-context full-input AbductGRN rerun. |
| [code/src/run_beeline_expanded.py](../code/src/run_beeline_expanded.py) | Fit the remaining BEELINE generating networks under explicit TF policies. |
| [code/src/run_beeline_expanded_trees.py](../code/src/run_beeline_expanded_trees.py) | Run matched Arboreto GENIE3/GRNBoost2 for added BEELINE networks. |
| [code/src/run_bmmc_cd16_score.py](../code/src/run_bmmc_cd16_score.py) | Run locked RNA score on exploratory CD16+ monocyte cells. |
| [code/src/run_bmmc_cd16_tree_baselines.py](../code/src/run_bmmc_cd16_tree_baselines.py) | Tree comparator scores on exploratory CD16+ monocyte training cells. |
| [code/src/run_bmmc_cd8_abductgrn.py](../code/src/run_bmmc_cd8_abductgrn.py) | Fit locked tuned and original AbductGRN models on reserved CD8 training RNA. |
| [code/src/run_bmmc_cd8_tree_baselines.py](../code/src/run_bmmc_cd8_tree_baselines.py) | Run GENIE3 and GRNBoost2 on the reserved CD8 training cells only. |
| [code/src/run_bmmc_data_driven_abductgrn.py](../code/src/run_bmmc_data_driven_abductgrn.py) | Re-fit AbductGRN on the 20 TF x 100 target pilot, not the full panel. |
| [code/src/run_bmmc_data_driven_tree_baselines.py](../code/src/run_bmmc_data_driven_tree_baselines.py) | Run Arboreto GENIE3 and GRNBoost2 on the 20x100 pilot panel. |
| [code/src/run_bmmc_differential_case.py](../code/src/run_bmmc_differential_case.py) | Four-lineage BMMC AbductGRN case study with a common edge universe. |
| [code/src/run_bmmc_ery_score.py](../code/src/run_bmmc_ery_score.py) | Fit pre-score and locked score models on Erythroblast training RNA. |
| [code/src/run_bmmc_ery_tree_baselines.py](../code/src/run_bmmc_ery_tree_baselines.py) | Run fixed tree comparators on Erythroblast training cells. |
| [code/src/run_bmmc_full_abductgrn.py](../code/src/run_bmmc_full_abductgrn.py) | Fit AbductGRN on every selected TF and DE gene in one BMMC context. |
| [code/src/run_bmmc_full_tree_baselines.py](../code/src/run_bmmc_full_tree_baselines.py) | Resumable full-TF GENIE3/GRNBoost2 fits for every covered target. |
| [code/src/run_bmmc_proery_score.py](../code/src/run_bmmc_proery_score.py) | Run locked score models on fallback training RNA. |
| [code/src/run_bmmc_proery_tree_baselines.py](../code/src/run_bmmc_proery_tree_baselines.py) | Run tree baselines on fallback training RNA. |
| [code/src/run_bmmc_transitional_abductgrn.py](../code/src/run_bmmc_transitional_abductgrn.py) | Fit original and development-locked rules on reserved transitional B RNA. |
| [code/src/run_bmmc_transitional_tree_baselines.py](../code/src/run_bmmc_transitional_tree_baselines.py) | Run fixed tree comparators on transitional B training cells. |
| [code/src/run_bmmc_tree_benchmarks.py](../code/src/run_bmmc_tree_benchmarks.py) | Matched RNA-only tree baselines for the four-context BMMC case study. |
| [code/src/run_case_full_candidates.py](../code/src/run_case_full_candidates.py) | Run AbductGRN on every audited expressed TF and DE target in one context. |
| [code/src/run_celloracle_beeline_gold.py](../code/src/run_celloracle_beeline_gold.py) | CellOracle 0.20.0 on BEELINE networks with no motif restriction. |
| [code/src/run_celloracle_bmmc.py](../code/src/run_celloracle_bmmc.py) | Run CellOracle 0.20.0 on a supplied matched BMMC training gene panel. |
| [code/src/run_experiments.py](../code/src/run_experiments.py) | Run reproducible exploratory AbductGRN experiments on local BEELINE data. |
| [code/src/run_followup_additional.py](../code/src/run_followup_additional.py) | Additional curated simulation families with independent JASPAR TF annotation. |
| [code/src/run_followup_batch.py](../code/src/run_followup_batch.py) | Run prespecified GSD and HSC repeats with measured cost and calibration. |
| [code/src/run_functional_parameter_sensitivity.py](../code/src/run_functional_parameter_sensitivity.py) | Apply expression-only tuning to locked K562 and BMMC validation designs. |
| [code/src/run_hesc_case_analysis.py](../code/src/run_hesc_case_analysis.py) | Reproduce the hESC case panels using the same pipeline as the mouse case. |
| [code/src/run_paper_style_sensitivity.py](../code/src/run_paper_style_sensitivity.py) | Expression-only tuning and BEELINE cell-count sensitivity. |
| [code/src/run_real_beeline_batch.py](../code/src/run_real_beeline_batch.py) | RNA-only runs on seven BEELINE real datasets, then separate partial ChIP evaluation. |
| [code/src/run_real_parameter_sensitivity.py](../code/src/run_real_parameter_sensitivity.py) | Expression-CV parameter sensitivity on real BEELINE RNA with partial ChIP checks. |
| [code/src/run_sergio_truth_benchmark.py](../code/src/run_sergio_truth_benchmark.py) | Matched AbductGRN, GENIE3, GRNBoost2 runs on SERGIO 100G RNA. |
| [code/src/run_synthetic_batch.py](../code/src/run_synthetic_batch.py) | Two synthetic BEELINE topologies with an all-gene regulator diagnostic policy. |
| [code/src/run_tree_baselines.py](../code/src/run_tree_baselines.py) | GENIE3 and GRNBoost2 official Arboreto baselines on matched BEELINE edges. |
| [code/src/score_beeline_method_networks.py](../code/src/score_beeline_method_networks.py) | Evaluate final BEELINE edge sets with explicit method-specific extraction. |
| [code/src/score_bmmc_data_driven_benchmark.py](../code/src/score_bmmc_data_driven_benchmark.py) | Score completed 20x100 BMMC pilot reruns on the same covered PU reference. |
| [code/src/score_bmmc_full_benchmark.py](../code/src/score_bmmc_full_benchmark.py) | Score six completed full-scope BMMC reruns on covered structural pairs. |
| [code/src/score_granie_bmmc.py](../code/src/score_granie_bmmc.py) | Score completed, official GRaNIE eGRNs on the frozen four-context BMMC panel. |
| [code/src/score_linger_bmmc.py](../code/src/score_linger_bmmc.py) | Append official LINGER BMMC scores without rewriting existing method rows. |
| [code/src/score_top20_auroc_all.py](../code/src/score_top20_auroc_all.py) | Compute within-prefix AUROC for all frozen BMMC and BEELINE benchmarks. |
| [code/src/select_bmmc_data_driven_panel.py](../code/src/select_bmmc_data_driven_panel.py) | Select BMMC TFs and differential targets without looking at edge labels. |
| [code/src/splice_full_case_section.py](../code/src/splice_full_case_section.py) | Replace the V9 small-panel case subsection with the full-input rerun subsection. |
| [code/src/summarize_experiments.py](../code/src/summarize_experiments.py) | Summarize saved predictions; absolute Spearman is a diagnostic comparator. |
| [code/src/summarize_followup.py](../code/src/summarize_followup.py) | Summarize follow-up experiments without treating partial references as full truth. |
| [code/src/summarize_full_case_grn.py](../code/src/summarize_full_case_grn.py) | Summarize completed full-input, budgeted case GRN runs without loading all pairs. |
| [code/src/summarize_paper_style_sensitivity.py](../code/src/summarize_paper_style_sensitivity.py) | Summarize paired cell-count and expression-CV sensitivity without test tuning. |
| [code/src/summarize_split_reproducibility.py](../code/src/summarize_split_reproducibility.py) | Tie-aware summary of disjoint-half network reproducibility. |
| [code/src/tests/test_external_evaluation.py](../code/src/tests/test_external_evaluation.py) |  |
| [code/src/tests/test_multiome_rescue.py](../code/src/tests/test_multiome_rescue.py) |  |
| [code/src/tests/test_parameter_tuning.py](../code/src/tests/test_parameter_tuning.py) |  |
| [code/src/tests/test_pipeline.py](../code/src/tests/test_pipeline.py) |  |
| [code/src/tests/test_promoter_prior.py](../code/src/tests/test_promoter_prior.py) |  |
| [code/src/tune_abductgrn_bmmc_development.py](../code/src/tune_abductgrn_bmmc_development.py) | Small, fixed parameter search on four previously examined BMMC contexts. |
| [code/src/tune_abductgrn_full_score_oof.py](../code/src/tune_abductgrn_full_score_oof.py) | Cross-fit AbductGRN ranking parameters across four BMMC contexts. |
| [code/src/tune_beeline_three_abductgrn.py](../code/src/tune_beeline_three_abductgrn.py) | Exploratory parameter search for three BEELINE families; comparators are untouched. |
| [code/src/tune_bmmc_discovery_prediction.py](../code/src/tune_bmmc_discovery_prediction.py) | Select spline dimension and group penalty from discovery RNA alone. |
| [code/src/tune_bmmc_module_prediction.py](../code/src/tune_bmmc_module_prediction.py) | Tune module count and TF penalty using discovery-only module prediction. |
| [code/src/tune_bmmc_weights_fixed_development.py](../code/src/tune_bmmc_weights_fixed_development.py) | Tune existing multiome weights on non-CD4 development contexts only. |
| [code/src/tune_edge_score_bmmc.py](../code/src/tune_edge_score_bmmc.py) | Tune candidate ranking on six already inspected BMMC contexts only. |
| [code/src/tune_parent_expansion_bmmc.py](../code/src/tune_parent_expansion_bmmc.py) | Finite development search for parent expansion; never reads transitional B labels. |
| [code/src/update_beeline_paper_tables.py](../code/src/update_beeline_paper_tables.py) | Embed the frozen ten-network BEELINE benchmark tables in V9 LaTeX. |
| [code/src/write_bmmc_data_driven_motifs.py](../code/src/write_bmmc_data_driven_motifs.py) | Export the first HOCOMOCO12 CORE matrix for each selected BMMC TF. |
| [render_case_enrichment_panels.py](../render_case_enrichment_panels.py) | Redraw mouse and hESC GO/KEGG panels from saved enrichment results. |
| [render_heargrn_framework.py](../render_heargrn_framework.py) | Update framework labels while preserving its existing vector layout. |
| [render_heargrn_paper_figures.py](../render_heargrn_paper_figures.py) | Redraw and collect every manuscript panel in code/paper_result. |
| [render_hesc_figure4.py](../render_hesc_figure4.py) | Render the six hESC case panels and save PDFs in code/paper_result. |
| [render_mouse_figure3.py](../render_mouse_figure3.py) | Redraw manuscript Figure 3 and collect six panel PDFs in code/paper_result. |
| [run_mouse_figure3_analysis.py](../run_mouse_figure3_analysis.py) | Run the mouse HSPC analysis and render Figure 3 panels as separate PDFs. |
| [tools/check_environment.py](../tools/check_environment.py) | Report interpreter, optional dependencies and configured data paths. |
| [tools/generate_toy.py](../tools/generate_toy.py) | Generate a small artificial smoke-test input, not a paper benchmark. |
| [tools/prepare_beeline_layout.py](../tools/prepare_beeline_layout.py) | Copy extracted BEELINE v4 inputs into the layout used by analysis scripts. |
| [tools/prepare_frozen_benchmarks.py](../tools/prepare_frozen_benchmarks.py) | Verify and install the small frozen score tables required for benchmark plots. |
| [tools/run_beeline_paper.py](../tools/run_beeline_paper.py) | Run the three BEELINE families with recorded settings, without retuning. |
| [tools/run_script.py](../tools/run_script.py) | Run a scientific script with code/ as working directory using this interpreter. |

"""Reproducible small-panel SCENIC+ cell-line benchmark.

No supplied network labels are used. The operational reference marks a TF-gene
pair supported when its ChIP peak overlaps the target promoter (±2 kb), or a
5-kb Hi-C bin contacting the target's TSS bin. Contacts must exceed the cell
line's genome-wide 75th percentile and be at least 10 kb distal. All remaining
pairs are *unlabelled*, not verified negatives. Thus AP/AUROC are agreement
scores with this positive-unlabelled reference, not causal accuracy.
"""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import shutil
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from arboreto.algo import RF_KWARGS, SGBM_KWARGS
from arboreto.core import infer_partial_network
from scipy.io import mmwrite
from scipy.sparse import csr_matrix
from sklearn.metrics import average_precision_score, roc_auc_score

from heargrn import Config, run_dataset
from heargrn.multiome_rescue import apply_multiome_rescue
from score_bmmc_data_driven_benchmark import expected_topk


CODE = Path(__file__).resolve().parents[1]
DEFAULT_DATA = cellline_path('')
DEFAULT_OUTPUT = CODE / "result" / "scenicplus_six_cell_lines"
DEFAULT_GTF = data_path('gencode.V49.annotation.gtf')
PRIOR = CODE / "result" / "bmmc_differential_case" / "celloracle_hg38_promoter_prior.parquet"
CELL_LINES = ("GM12878", "A549", "HepG2", "IMR90", "K562", "MCF7")
METHODS = ("AbductGRN-RNA", "AbductGRN+MultiomeRescue", "GENIE3",
           "GRNBoost2", "Pando", "FigR", "CellOracle")
SEED = 20261013


def hash_file(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            value.update(block)
    return value.hexdigest()


def decode(values):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in values]


def csr(group):
    return csr_matrix((group["data"][:], group["indices"][:], group["indptr"][:]),
                      shape=tuple(group.attrs["shape"]))


def annotation_map(gtf: Path, wanted: set[str]):
    if not gtf.exists():
        raise FileNotFoundError(gtf)
    name_pattern = re.compile(r'gene_name "([^"]+)"')
    id_pattern = re.compile(r'gene_id "([^"]+)"')
    type_pattern = re.compile(r'gene_type "([^"]+)"')
    found = {}
    with gtf.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            gene_type = type_pattern.search(fields[8])
            if gene_type is None or gene_type.group(1) != "protein_coding":
                continue
            match = name_pattern.search(fields[8])
            if match and match.group(1) in wanted and match.group(1) not in found:
                uid = id_pattern.search(fields[8])
                found[match.group(1)] = (fields[0], int(fields[3]), int(fields[4]),
                                        fields[6], uid.group(1) if uid else "")
            if len(found) == len(wanted):
                break
    return found


def chip_tfs(path: Path) -> set[str]:
    source = pq.ParquetFile(path)
    result = set()
    for i in range(source.num_row_groups):
        result.update(x for x in source.read_row_group(i, columns=["tf_name"])
                      .column(0).to_pylist() if x)
    return result


def write_lines(path: Path, values):
    path.write_text("\n".join(values) + "\n", encoding="utf-8")


def require_panel(folder: Path):
    path = folder / "panel.json"
    if not path.exists():
        raise FileNotFoundError(f"Prepare the panel first: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def prepare(args):
    source = args.data_root / args.cell_line
    folder = args.output_root / args.cell_line
    if folder.exists() and (folder / "panel.json").exists() and not args.force:
        existing = require_panel(folder)
        if (existing.get("requested_tfs") != args.tfs or
                existing.get("requested_targets") != args.targets):
            raise ValueError("Existing panel differs from requested size; rerun with --force")
        print(args.cell_line, "prepared; use --force to rebuild", flush=True)
        return
    for name in ("rna_origin.h5ad", "atac_origin.h5ad", "combined_chip_seq.parquet",
                 "hic_data_new.pkl"):
        if not (source / name).exists():
            raise FileNotFoundError(source / name)
    folder.mkdir(parents=True, exist_ok=True)
    prior_names = set(pq.ParquetFile(PRIOR).schema.names) - {"peak_id", "gene_short_name"}
    eligible_tf = chip_tfs(source / "combined_chip_seq.parquet") & prior_names
    with h5py.File(source / "rna_origin.h5ad") as h:
        cells = decode(h["obs/_index"][:])
        genes = decode(h["var/Geneid"][:])
        raw = csr(h["X"])
    if len(genes) != len(set(genes)) or len(cells) != len(set(cells)):
        raise ValueError("Duplicate RNA genes or cells")
    eligible_tf &= set(genes)
    if len(eligible_tf) < 2:
        raise ValueError("Fewer than two RNA-observed, ChIP-profiled, prior-covered TFs")
    library = np.asarray(raw.sum(axis=1)).ravel()
    normalized = raw.astype(np.float32)
    row_ids = np.repeat(np.arange(raw.shape[0]), np.diff(raw.indptr))
    normalized.data = np.log1p(normalized.data *
                               (1e4 / np.maximum(library[row_ids], 1)))
    mean = np.asarray(normalized.mean(axis=0)).ravel()
    squared = normalized.copy()
    squared.data **= 2
    variance = np.asarray(squared.mean(axis=0)).ravel() - mean ** 2
    rank = sorted(range(len(genes)), key=lambda i: (-variance[i], genes[i]))
    names = {g: i for i, g in enumerate(genes)}
    tf_candidates = sorted(eligible_tf, key=lambda g: (-variance[names[g]], g))
    target_candidates = [genes[i] for i in rank if genes[i] not in eligible_tf][:max(300, 5 * args.targets)]
    ann = annotation_map(args.gtf, set(tf_candidates + target_candidates))
    tfs = [g for g in tf_candidates if g in ann][:args.tfs]
    targets = [g for g in target_candidates if g in ann and g not in tfs][:args.targets]
    if len(tfs) < 2 or len(targets) < args.targets:
        raise ValueError(f"Insufficient annotated panel: {len(tfs)} TF, {len(targets)} targets")
    panel_genes = tfs + targets
    x = normalized[:, [names[g] for g in panel_genes]].toarray().astype(np.float64)
    input_dir = folder / "input"
    input_dir.mkdir(exist_ok=True)
    with (input_dir / "ExpressionData.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow([""] + cells)
        for j, gene in enumerate(panel_genes):
            writer.writerow([gene] + x[:, j].tolist())
    write_lines(input_dir / "tfs.txt", tfs)
    pando = folder / "pando_input"
    figr = folder / "figr_input"
    pando.mkdir(exist_ok=True)
    figr.mkdir(exist_ok=True)
    with gzip.open(pando / "rna.mtx.gz", "wb") as stream:
        mmwrite(stream, raw[:, [names[g] for g in panel_genes]].T)
    for name, values in (("genes.txt", panel_genes), ("cells.txt", cells),
                         ("tfs.txt", tfs), ("targets.txt", targets)):
        write_lines(pando / name, values)
    with (pando / "gene_annotations.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["gene", "chrom", "start", "end", "strand", "gene_id"])
        for gene in panel_genes:
            writer.writerow([gene, *ann[gene]])
    with h5py.File(source / "atac_origin.h5ad") as h:
        atac_cells = decode(h["obs/_index"][:])
        if set(atac_cells) != set(cells):
            raise ValueError("RNA and ATAC cell IDs differ")
        atac_order = np.array([atac_cells.index(c) for c in cells], dtype=int)
        peaks = decode(h["var/_index"][:])
        atac = csr(h["X"])[atac_order]
    intervals = []
    for gene in targets:
        chrom, start, end, strand, _ = ann[gene]
        tss = start if strand == "+" else end
        intervals.append((chrom, tss - 100000, tss + 100000))
    selected = []
    for i, peak in enumerate(peaks):
        try:
            chrom, left, right = peak.rsplit("-", 2)
            left, right = int(left), int(right)
        except ValueError:
            continue
        if any(chrom == c and right >= lo and left <= hi for c, lo, hi in intervals):
            selected.append(i)
    with gzip.open(pando / "atac.mtx.gz", "wb") as stream:
        mmwrite(stream, atac[:, selected].T)
    write_lines(pando / "peaks.txt", [peaks[i] for i in selected])
    for name in ("genes.txt", "cells.txt", "gene_annotations.tsv", "rna.mtx.gz"):
        shutil.copyfile(pando / name, figr / name)
    with gzip.open(figr / "atac.mtx.gz", "wb") as stream:
        mmwrite(stream, atac.T)
    write_lines(figr / "peaks.txt", peaks)
    panel = {
        "cell_line": args.cell_line, "source": str(source), "cells": len(cells),
        "requested_tfs": args.tfs, "requested_targets": args.targets,
        "tfs": tfs, "targets": targets, "pairs": len(tfs) * len(targets),
        "pando_cis_peaks": len(selected), "figr_all_peaks": len(peaks),
        "selection": "RNA logCP10k variance; TFs must have ChIP and hg38 motif-prior coverage; GENCODE protein-coding non-TF targets",
        "reference": "ChIP-seq occupancy at promoter or distal Hi-C contact bin; other pairs unlabelled",
        "source_sizes": {name: (source / name).stat().st_size for name in
                         ("rna_origin.h5ad", "atac_origin.h5ad",
                          "combined_chip_seq.parquet", "hic_data_new.pkl")},
    }
    (folder / "panel.json").write_text(json.dumps(panel, indent=2), encoding="utf-8")
    print(args.cell_line, "prepared", len(tfs), "TF", len(targets), "targets",
          len(cells), "cells", len(selected), "cis peaks", flush=True)


def build_reference(args):
    folder = args.output_root / args.cell_line
    if (folder / "structural_reference.csv").exists() and not args.force:
        existing = json.loads((folder / "reference_manifest.json").read_text(encoding="utf-8"))
        if not math.isclose(float(existing["contact_quantile"]), args.contact_quantile):
            raise ValueError("Existing reference uses another contact quantile; rerun with --force")
        print(args.cell_line, "reference cached; use --force to rebuild", flush=True)
        return
    panel = require_panel(folder)
    source = args.data_root / args.cell_line
    ann = pd.read_csv(folder / "pando_input" / "gene_annotations.tsv", sep="\t")
    ann = ann.set_index("gene")
    tss = {gene: (str(ann.loc[gene, "chrom"]),
                  int(ann.loc[gene, "start"] if ann.loc[gene, "strand"] == "+"
                      else ann.loc[gene, "end"])) for gene in panel["targets"]}
    # The supplied Hi-C pickles are pandas DataFrames. Load one cell line at a
    # time; GM12878 in particular needs several GB of free RAM for unpickling.
    hic = pd.read_pickle(source / "hic_data_new.pkl")
    required = {"chr1", "start1", "end1", "chr2", "start2", "end2", "contact_count"}
    if not required.issubset(hic.columns):
        raise ValueError(f"Hi-C columns missing: {required - set(hic.columns)}")
    widths = (hic.end1.iloc[:100000] - hic.start1.iloc[:100000]).to_numpy()
    bin_width = int(pd.Series(widths).mode().iloc[0])
    if bin_width <= 0 or not ((hic.end1 - hic.start1).eq(bin_width).all() and
                              (hic.end2 - hic.start2).eq(bin_width).all()):
        raise ValueError("Hi-C bins must have one uniform width")
    threshold = float(hic.contact_count.quantile(args.contact_quantile))
    chroms = sorted(set(hic.chr1.unique()) | set(hic.chr2.unique()))
    chrom_index = {chrom: i for i, chrom in enumerate(chroms)}
    c1 = pd.Categorical(hic.chr1, categories=chroms).codes
    c2 = pd.Categorical(hic.chr2, categories=chroms).codes
    s1 = hic.start1.to_numpy()
    s2 = hic.start2.to_numpy()
    contact = hic.contact_count.to_numpy()
    distal_bins = defaultdict(dict)
    target_contact_rows = {}
    for gene, (chrom, position) in tss.items():
        if chrom not in chrom_index:
            target_contact_rows[gene] = 0
            continue
        code = chrom_index[chrom]
        anchor = position // bin_width * bin_width
        mask1 = (c1 == code) & (s1 == anchor) & (contact >= threshold)
        mask2 = (c2 == code) & (s2 == anchor) & (contact >= threshold)
        indices1 = np.flatnonzero(mask1)
        indices2 = np.flatnonzero(mask2)
        target_contact_rows[gene] = int(len(indices1) + len(indices2))
        for indices, opposite_c, opposite_s in ((indices1, c2, s2),
                                                 (indices2, c1, s1)):
            for i in indices:
                other_chrom = chroms[int(opposite_c[i])]
                other_start = int(opposite_s[i])
                if other_chrom == chrom and abs(other_start - anchor) < 10000:
                    continue
                key = (other_chrom, other_start)
                distal_bins[key][gene] = max(distal_bins[key].get(gene, 0.0),
                                             float(contact[i]))
    del hic
    promoter_bins = defaultdict(list)
    for gene, (chrom, position) in tss.items():
        for b in range((position - 2000) // bin_width * bin_width,
                       (position + 2000) // bin_width * bin_width + 1, bin_width):
            promoter_bins[(chrom, b)].append((gene, position))
    support = defaultdict(lambda: {"promoter": 0, "distal": 0, "max_contact": 0.0})
    eligible_tf = set(panel["tfs"])
    chip = pq.ParquetFile(source / "combined_chip_seq.parquet")
    examined = 0
    for batch in chip.iter_batches(batch_size=100000,
                                   columns=["chrom", "start", "end", "tf_name", "cell_type"]):
        frame = batch.to_pandas()
        frame = frame[frame.tf_name.isin(eligible_tf) &
                      frame.cell_type.eq(args.cell_line)]
        examined += len(frame)
        for row in frame.itertuples(index=False):
            if pd.isna(row.chrom) or pd.isna(row.start) or pd.isna(row.end):
                continue
            left, right = int(row.start), int(row.end)
            if right <= left:
                continue
            for b in range(left // bin_width * bin_width,
                           (right - 1) // bin_width * bin_width + 1, bin_width):
                key = (row.chrom, b)
                for gene, position in promoter_bins.get(key, ()):
                    if left <= position + 2000 and right >= position - 2000:
                        support[(row.tf_name, gene)]["promoter"] += 1
                for gene, strength in distal_bins.get(key, {}).items():
                    evidence = support[(row.tf_name, gene)]
                    evidence["distal"] += 1
                    evidence["max_contact"] = max(evidence["max_contact"], strength)
    rows = []
    for tf in panel["tfs"]:
        for gene in panel["targets"]:
            if tf == gene:
                continue
            evidence = support[(tf, gene)]
            rows.append({"regulator": tf, "target": gene,
                         "structural_positive": int(evidence["promoter"] > 0 or
                                                    evidence["distal"] > 0),
                         "chip_promoter_positive": int(evidence["promoter"] > 0),
                         "chip_hic_distal_positive": int(evidence["distal"] > 0),
                         "chip_promoter_peaks": evidence["promoter"],
                         "chip_distal_contact_peaks": evidence["distal"],
                         "max_contact": evidence["max_contact"]})
    reference = pd.DataFrame(rows)
    reference.to_csv(folder / "structural_reference.csv", index=False)
    metadata = {
        "reference": "positive-unlabelled ChIP-seq occupancy and Hi-C contact",
        "cell_line": args.cell_line, "pairs": len(reference),
        "structural_positives": int(reference.structural_positive.sum()),
        "chip_promoter_positives": int(reference.chip_promoter_positive.sum()),
        "chip_hic_distal_positives": int(reference.chip_hic_distal_positive.sum()),
        "unlabelled_pairs": int(reference.structural_positive.eq(0).sum()),
        "contact_quantile": args.contact_quantile,
        "contact_threshold": threshold, "hic_bin_width": bin_width,
        "minimum_distal_distance_bp": 10000, "promoter_window_bp": 2000,
        "selected_tf_chip_peaks_examined": examined,
        "target_contact_rows": target_contact_rows,
        "chip_sha256": hash_file(source / "combined_chip_seq.parquet"),
        "hic_sha256": hash_file(source / "hic_data_new.pkl"),
        "warning": "No unsupported pair is a verified negative. No perturbation truth is supplied."
    }
    (folder / "reference_manifest.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(args.cell_line, "reference", len(reference), "pairs",
          metadata["structural_positives"], "supported", flush=True)


def fit_rna(args):
    folder = args.output_root / args.cell_line
    panel = require_panel(folder)
    pred_path = folder / "abductgrn" / "predicted_edges.csv"
    if not pred_path.exists() or args.force:
        cfg = replace(Config(), seed=SEED, max_real_tfs=len(panel["tfs"]),
                      max_real_targets=len(panel["targets"]),
                      parent_expansion="screened", edge_score_mode="gain_rank",
                      max_gene_competitors=8)
        run_dataset(folder / "input", folder / "abductgrn", cfg,
                    tf_names=set(panel["tfs"]))
    expression = pd.read_csv(folder / "input" / "ExpressionData.csv", index_col=0)
    chosen = list(expression.index)
    x = expression.to_numpy(dtype=float).T
    tf_matrix = x[:, [chosen.index(tf) for tf in panel["tfs"]]]
    chunks = folder / "tree_chunks"
    for method, kind, options in (("GENIE3", "RF", RF_KWARGS),
                                  ("GRNBoost2", "GBM", SGBM_KWARGS)):
        method_dir = chunks / method
        method_dir.mkdir(parents=True, exist_ok=True)
        for i, target in enumerate(panel["targets"], 1):
            dest = method_dir / f"{target}.csv"
            if dest.exists() and not args.force:
                continue
            frame = infer_partial_network(kind, options, tf_matrix, panel["tfs"],
                                          target, x[:, chosen.index(target)],
                                          include_meta=False, seed=SEED)
            frame.to_csv(dest, index=False)
            if i % 10 == 0:
                print(args.cell_line, method, i, "/", len(panel["targets"]), flush=True)
    rows = []
    for method in ("GENIE3", "GRNBoost2"):
        for target in panel["targets"]:
            path = chunks / method / f"{target}.csv"
            if not path.exists():
                raise FileNotFoundError(path)
            frame = pd.read_csv(path)
            rows.extend((method, row.TF, row.target, float(row.importance))
                        for row in frame.itertuples(index=False))
    pd.DataFrame(rows, columns=["method", "regulator", "target", "score"]).to_csv(
        folder / "tree_edges.csv", index=False)
    print(args.cell_line, "RNA methods complete", flush=True)


def rescue(args):
    folder = args.output_root / args.cell_line
    source = folder / "abductgrn" / "predicted_edges.csv"
    splits = json.loads((folder / "abductgrn" / "splits.json").read_text(encoding="utf-8"))
    with (folder / "input" / "ExpressionData.csv").open(newline="", encoding="utf-8") as stream:
        cells = next(csv.reader(stream))[1:]
    scored = apply_multiome_rescue(
        pd.read_csv(source), PRIOR, folder / "pando_input",
        np.asarray(splits["discovery_indices"], dtype=int), cells,
        motif_weight=1.0, open_weight=0.5, rna_screen_bonus=0.1)
    out = folder / "abductgrn_multiome"
    out.mkdir(exist_ok=True)
    scored.to_csv(out / "predicted_edges.csv", index=False)
    (out / "manifest.json").write_text(json.dumps({
        "fixed_weights": {"motif": 1.0, "discovery_ATAC": 0.5,
                          "RNA_screen_bonus": 0.1},
        "rna_prediction_sha256": hash_file(source),
        "motif_prior_sha256": hash_file(PRIOR),
        "atac_matrix_sha256": hash_file(folder / "pando_input" / "atac.mtx.gz"),
        "reference_used_for_inference": False,
    }, indent=2), encoding="utf-8")
    print(args.cell_line, "multiome rescue complete", flush=True)


def fbeta(precision: float, recall: float, beta: float = .1) -> float:
    denominator = beta * beta * precision + recall
    return ((1 + beta * beta) * precision * recall / denominator
            if denominator else 0.0)


def read_method_scores(folder: Path, cell_line: str):
    predictions = pd.read_csv(folder / "abductgrn" / "predicted_edges.csv")
    multiome = pd.read_csv(folder / "abductgrn_multiome" / "predicted_edges.csv")
    trees = pd.read_csv(folder / "tree_edges.csv")
    pando = pd.read_csv(folder / "pando_input" / "pando_coefficients.csv")
    figr = pd.read_csv(folder / "figr_input" / "figr_grn.csv")
    oracle = pd.read_csv(folder / "celloracle_grn.csv")
    pando["score"] = pando.estimate.abs()
    figr["score"] = figr.Score.abs()
    oracle["score"] = oracle.coef_mean.abs()
    scores = {
        "AbductGRN-RNA": predictions[["regulator", "target", "score"]],
        "AbductGRN+MultiomeRescue": multiome[["regulator", "target", "score"]],
        "GENIE3": trees.loc[trees.method.eq("GENIE3"), ["regulator", "target", "score"]],
        "GRNBoost2": trees.loc[trees.method.eq("GRNBoost2"), ["regulator", "target", "score"]],
        "Pando": (pando.groupby(["tf", "target"], as_index=False).score.max()
                  .rename(columns={"tf": "regulator"})),
        "FigR": (figr.groupby(["Motif", "DORC"], as_index=False).score.max()
                 .rename(columns={"Motif": "regulator", "DORC": "target"})),
        "CellOracle": (oracle.groupby(["source", "target"], as_index=False).score.max()
                       .rename(columns={"source": "regulator"})),
    }
    if set(scores) != set(METHODS):
        raise AssertionError(f"Method mismatch for {cell_line}")
    return scores


def score(args):
    folder = args.output_root / args.cell_line
    reference = pd.read_csv(folder / "structural_reference.csv")
    if reference.duplicated(["regulator", "target"]).any():
        raise ValueError("Duplicate reference pairs")
    scores = read_method_scores(folder, args.cell_line)
    results, edge_tables = [], []
    references = ("structural_positive", "chip_promoter_positive",
                  "chip_hic_distal_positive")
    for reference_name in references:
        if reference_name not in reference:
            raise ValueError(f"Reference column absent: {reference_name}")
        y = reference[reference_name].to_numpy(dtype=int)
        prevalence = float(y.mean())
        valid = 0 < y.sum() < len(y)
        for method in METHODS:
            frame = scores[method]
            if frame.duplicated(["regulator", "target"]).any():
                raise ValueError(f"Duplicate {method} predictions")
            aligned = reference.merge(frame, on=["regulator", "target"],
                                      how="left", validate="one_to_one")
            values = aligned.score.fillna(0).to_numpy(dtype=float)
            if not np.isfinite(values).all() or (values < 0).any():
                raise ValueError(f"Invalid {method} scores")
            k, precision, recall, f1 = (expected_topk(y, values)
                                        if valid else
                                        (math.ceil(.2 * len(y)), np.nan, np.nan, np.nan))
            results.append({
                "cell_line": args.cell_line, "reference": reference_name,
                "method": method, "pairs": len(y), "positives": int(y.sum()),
                "prevalence": prevalence, "top_k": k,
                "method_scored_pairs": int(aligned.score.notna().sum()),
                "nonzero_scores": int((values > 0).sum()),
                "precision_at_k": precision, "recall_at_k": recall,
                "f1_at_k": f1, "f01_at_k": fbeta(precision, recall),
                "ap": (float(average_precision_score(y, values)) if valid else np.nan),
                "auroc": (float(roc_auc_score(y, values)) if valid else np.nan),
            })
            edge_tables.append(aligned.assign(reference=reference_name,
                                              method=method, score=values))
    result = pd.DataFrame(results)
    result.to_csv(folder / "metrics.csv", index=False)
    pd.concat(edge_tables, ignore_index=True).to_csv(folder / "scored_pairs.csv", index=False)
    (folder / "scoring_manifest.json").write_text(json.dumps({
        "status": "small_panel_positive_unlabelled_structural_agreement",
        "references": {
            "structural_positive": "promoter ChIP or distal ChIP+Hi-C",
            "chip_promoter_positive": "ChIP peak overlaps target TSS +/- 2 kb",
            "chip_hic_distal_positive": "ChIP peak overlaps a distal Hi-C bin contacting target TSS bin"
        },
        "score_policy": "Absent predictions score zero; missing method files cause an error.",
        "top_k_policy": "ceil(20% of all selected TF-target pairs); boundary ties use expected true positives.",
        "rank_metrics": "AP and AUROC use the full selected pair list.",
        "warning": "Zero means no observed structural support, not a verified biological negative. These metrics are reference agreement, not causal GRN accuracy.",
    }, indent=2), encoding="utf-8")
    print(result.to_string(index=False), flush=True)


def summarize(args):
    tables = []
    for cell_line in args.cell_lines:
        path = args.output_root / cell_line / "metrics.csv"
        if not path.exists():
            raise FileNotFoundError(f"Missing cell-line result: {path}")
        frame = pd.read_csv(path)
        if (set(frame.method) != set(METHODS) or
                set(frame.reference) != {"structural_positive", "chip_promoter_positive",
                                         "chip_hic_distal_positive"} or
                len(frame) != 3 * len(METHODS)):
            raise ValueError(f"Incomplete method table: {cell_line}")
        tables.append(frame)
    combined = pd.concat(tables, ignore_index=True)
    args.output_root.mkdir(parents=True, exist_ok=True)
    combined.to_csv(args.output_root / "all_metrics.csv", index=False)
    numeric = ["precision_at_k", "recall_at_k", "f1_at_k", "f01_at_k", "ap", "auroc"]
    macro = combined.groupby(["reference", "method"], sort=False)[numeric].mean().reset_index()
    valid = combined.groupby(["reference", "method"], sort=False).auroc.count()
    macro["valid_cell_lines"] = [int(valid.loc[(row.reference, row.method)])
                                 for row in macro.itertuples()]
    macro.to_csv(args.output_root / "macro_metrics.csv", index=False)
    print("Saved", args.output_root / "all_metrics.csv", flush=True)
    print(macro.to_string(index=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "reference", "fit-rna",
                                          "rescue", "score", "summarize"))
    parser.add_argument("--cell-line", choices=CELL_LINES)
    parser.add_argument("--cell-lines", nargs='+', choices=CELL_LINES, default=list(CELL_LINES),
                        help='Cell lines to combine in summarize (default: historical six)')
    parser.add_argument("--data-root", type=Path, default=DEFAULT_DATA)
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--gtf", type=Path, default=DEFAULT_GTF)
    parser.add_argument("--tfs", type=int, default=8)
    parser.add_argument("--targets", type=int, default=40)
    parser.add_argument("--contact-quantile", type=float, default=.75)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    if args.stage != "summarize" and args.cell_line is None:
        parser.error("--cell-line is required except for summarize")
    if args.tfs < 2 or args.targets < 2 or not 0 < args.contact_quantile < 1:
        parser.error("Use at least two TFs and targets and a contact quantile in (0,1)")
    stages = {"prepare": prepare, "reference": build_reference,
              "fit-rna": fit_rna, "rescue": rescue,
              "score": score, "summarize": summarize}
    stages[args.stage](args)


if __name__ == "__main__":
    main()

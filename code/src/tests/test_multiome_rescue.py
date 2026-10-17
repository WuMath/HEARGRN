import gzip
import csv
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmwrite
from scipy.sparse import csr_matrix

from heargrn.multiome_rescue import apply_multiome_rescue
from heargrn.pipeline import Config, run_dataset


class MultiomeRescueTests(unittest.TestCase):
    def test_discovery_only_atac_and_motif_candidate_rescue(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            prior = root / "prior.parquet"
            pd.DataFrame({"gene_short_name": ["G1", "G2"],
                          "T1": [1.0, 0.0]}).to_parquet(prior)
            (root / "cells.txt").write_text("c0\nc1\nc2\nc3\n")
            (root / "peaks.txt").write_text("chr1-100-200\n")
            pd.DataFrame({"gene": ["G1", "G2"], "chrom": ["chr1", "chr1"],
                          "start": [150, 10000], "end": [160, 10010],
                          "strand": ["+", "+"]}).to_csv(
                              root / "gene_annotations.tsv", sep="\t", index=False)
            rows = pd.DataFrame({"regulator": ["T1", "T1"],
                                 "target": ["G1", "G2"],
                                 "candidate": [0, 1],
                                 "state": ["NotProposed", "Uncertain"],
                                 "score": [0.0, 0.0]})
            def write_atac(last_two):
                matrix = csr_matrix([[1, 0, *last_two]])
                with gzip.open(root / "atac.mtx.gz", "wb") as stream:
                    mmwrite(stream, matrix)
            write_atac([0, 0])
            first = apply_multiome_rescue(rows, prior, root, np.array([0, 1]),
                                           ["c0", "c1", "c2", "c3"])
            write_atac([9, 9])
            second = apply_multiome_rescue(rows, prior, root, np.array([0, 1]),
                                            ["c0", "c1", "c2", "c3"])
            pd.testing.assert_frame_equal(first, second)
            self.assertEqual(first.candidate.tolist(), [1, 1])
            self.assertEqual(first.prior_rescued.tolist(), [1, 0])
            self.assertEqual(first.state.tolist(), ["PriorProposed", "Uncertain"])
            self.assertGreater(first.score.iloc[0], first.score.iloc[1])
            with self.assertRaises(ValueError):
                apply_multiome_rescue(rows, prior, root, np.array([0, 1]),
                                      ["wrong", "c1", "c2", "c3"])

    def test_pipeline_accepts_optional_multiome_rescue(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            data, multiome = root / "input", root / "multiome"
            data.mkdir()
            multiome.mkdir()
            cells = [f"c{i}" for i in range(40)]
            rng = np.random.default_rng(11)
            expression = rng.normal(size=(40, 3))
            with (data / "ExpressionData.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow([""] + cells)
                for j, gene in enumerate(("T1", "G1", "G2")):
                    writer.writerow([gene] + expression[:, j].tolist())
            (multiome / "cells.txt").write_text("\n".join(cells) + "\n")
            (multiome / "peaks.txt").write_text("chr1-100-200\n")
            pd.DataFrame({"gene": ["G1", "G2"], "chrom": ["chr1", "chr1"],
                          "start": [150, 10000], "end": [160, 10010],
                          "strand": ["+", "+"]}).to_csv(
                              multiome / "gene_annotations.tsv", sep="\t", index=False)
            with gzip.open(multiome / "atac.mtx.gz", "wb") as stream:
                mmwrite(stream, csr_matrix(np.ones((1, 40))))
            prior = root / "prior.parquet"
            pd.DataFrame({"gene_short_name": ["G1", "G2"],
                          "T1": [1.0, 0.0]}).to_parquet(prior)
            cfg = Config(modules=1, screen_repeats=1, tau_module=0, tau_gene=0,
                         parent_expansion="screened", edge_score_mode="gain_rank",
                         evidence_budget=0, promoter_prior_path=str(prior),
                         promoter_atac_dir=str(multiome))
            summary = run_dataset(data, root / "output", cfg, tf_names={"T1"})
            predictions = pd.read_csv(root / "output" / "predicted_edges.csv")
            self.assertEqual(summary["score_input"], "RNA_gain_plus_motif_and_discovery_ATAC")
            self.assertEqual(predictions.loc[predictions.target.eq("G1"), "promoter_motif"].iloc[0], 1)

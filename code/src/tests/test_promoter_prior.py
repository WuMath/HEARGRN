import tempfile
import unittest
from pathlib import Path
import csv

import numpy as np
import pandas as pd

from heargrn.promoter_prior import apply_promoter_prior
from heargrn.pipeline import Config, run_dataset


class PromoterPriorTests(unittest.TestCase):
    def test_prior_boosts_only_candidates_and_keeps_rna_score(self):
        with tempfile.TemporaryDirectory() as folder:
            prior_path = Path(folder) / "prior.parquet"
            pd.DataFrame({"gene_short_name": ["G1", "G2"],
                          "T1": [1.0, 1.0], "T2": [0.0, 0.0]}).to_parquet(prior_path)
            input_rows = pd.DataFrame({
                "regulator": ["T1", "T2", "T1"],
                "target": ["G1", "G1", "G2"],
                "candidate": [1, 1, 0],
                "score": [.2, .8, 0.0],
            })
            result = apply_promoter_prior(input_rows, prior_path, weight=1)
            self.assertEqual(result.score_rna.tolist(), [.2, .8, 0.0])
            self.assertEqual(result.promoter_motif.tolist(), [1.0, 0.0, 1.0])
            self.assertEqual(result.score.tolist(), [1.5, 1.0, 0.0])
            self.assertEqual(input_rows.score.tolist(), [.2, .8, 0.0])

    def test_invalid_weight(self):
        with self.assertRaises(ValueError):
            apply_promoter_prior(pd.DataFrame(), Path("missing.parquet"), weight=-1)

    def test_pipeline_optional_prior_stage(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            data = root / "input"
            data.mkdir()
            values = np.random.default_rng(8).normal(size=(40, 3))
            with (data / "ExpressionData.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow([""] + [f"c{i}" for i in range(40)])
                for j, name in enumerate(("T1", "G1", "G2")):
                    writer.writerow([name] + values[:, j].tolist())
            prior = root / "prior.parquet"
            pd.DataFrame({"gene_short_name": ["G1", "G2"],
                          "T1": [1.0, 0.0]}).to_parquet(prior)
            cfg = Config(modules=1, screen_repeats=1, tau_module=0, tau_gene=0,
                         parent_expansion="screened", edge_score_mode="gain_rank",
                         evidence_budget=0, promoter_prior_path=str(prior))
            run_dataset(data, root / "output", cfg, tf_names={"T1"})
            result = pd.read_csv(root / "output" / "predicted_edges.csv")
            g1 = result[result.target.eq("G1")].iloc[0]
            self.assertEqual(g1.promoter_motif, 1)
            self.assertEqual(g1.score, 1)
            self.assertEqual(g1.score_rna, 0)

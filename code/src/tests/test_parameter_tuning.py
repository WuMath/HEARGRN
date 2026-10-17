import unittest

import numpy as np

from heargrn.pipeline import Config, split_indices
from run_paper_style_sensitivity import tune_on_discovery


class ParameterTuningTests(unittest.TestCase):
    def test_inference_rows_cannot_change_discovery_tuning(self):
        rng = np.random.default_rng(42)
        x = rng.normal(size=(36, 7))
        genes = ["TF1", "TF2", "G1", "G2", "G3", "G4", "G5"]
        cfg = Config(seed=17, fit_iterations=15)
        _, inference = split_indices(len(x), cfg.discovery_fraction, cfg.seed)
        modified = x.copy()
        modified[inference] = rng.normal(loc=50, scale=20, size=modified[inference].shape)
        selected_a, grid_a = tune_on_discovery(x, genes, {"TF1", "TF2"}, cfg)
        selected_b, grid_b = tune_on_discovery(modified, genes, {"TF1", "TF2"}, cfg)
        self.assertEqual((selected_a.basis_dim, selected_a.lambda_ratio),
                         (selected_b.basis_dim, selected_b.lambda_ratio))
        self.assertEqual(grid_a, grid_b)


if __name__ == "__main__":
    unittest.main()

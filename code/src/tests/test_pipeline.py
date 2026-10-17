import tempfile
import csv
import unittest
from unittest.mock import patch
from pathlib import Path

import numpy as np

from heargrn.pipeline import (BeliefGraph, Config, Hypothesis, LazyEvidence, SplineBasis,
                                 average_precision, by_adjust, fit_additive, heldout_loss_test,
                                 rank_candidate_prediction_gains, read_reference,
                                 screen_frequency,
                                 run_dataset, split_indices)


class PipelineTests(unittest.TestCase):
    def test_spline_training_center_and_boundary(self):
        train = np.array([0, 0, 0.5, 1, 2, 3, 4], dtype=float)
        basis = SplineBasis.learn(train, 4)
        self.assertEqual(basis.transform(train).shape, (7, 4))
        np.testing.assert_allclose(basis.transform(train).mean(axis=0), 0, atol=1e-12)
        np.testing.assert_allclose(basis.transform(np.array([-2.])), basis.transform(np.array([0.])))
        np.testing.assert_allclose(basis.transform(np.array([5.])), basis.transform(np.array([4.])))

    def test_split_no_overlap(self):
        discovery, inference = split_indices(100, 0.6, 4)
        self.assertEqual(len(np.intersect1d(discovery, inference)), 0)
        self.assertEqual(len(discovery) + len(inference), 100)

    def test_reference_deduplicates_and_excludes_self(self):
        with tempfile.TemporaryDirectory() as folder:
            file = Path(folder) / "ref.csv"
            file.write_text("Gene1,Gene2,Type\na,b,+\na,b,+\na,a,-\n", encoding="utf-8")
            self.assertEqual(read_reference(file, ["a", "b"]), {("a", "b")})

    def test_parent_backtracking(self):
        graph = BeliefGraph(Config())
        graph.add(Hypothesis("p", "module", 0, 0, state="Supported"))
        graph.add(Hypothesis("c", "gene", 0, 1, parents={"p"}, state="Supported"))
        graph.nodes["p"].acquired = {"pred": -0.2, "stab": 0.0}
        graph.update_state("p")
        self.assertEqual(graph.nodes["c"].state, "Uncertain")
        self.assertTrue(any(e["event"] == "backtrack" for e in graph.events))

    def test_screened_expansion_can_query_child_without_supported_parent(self):
        graph = BeliefGraph(Config(parent_expansion="screened"))
        graph.add(Hypothesis("p", "module", 0, 0, state="Uncertain",
                             acquired={"pred": -0.1, "stab": 1.0, "cond": 0.1}))
        graph.add(Hypothesis("c", "gene", 0, 1, parents={"p"}))
        self.assertEqual(graph.next_pair()[0], "c")
        graph.nodes["c"].state = "Supported"
        graph._backtrack_parent("p")
        self.assertEqual(graph.nodes["c"].state, "Supported")

    def test_prediction_query_priority_can_use_budget_before_stability(self):
        cfg = Config(parent_expansion="screened", max_real_targets=101,
                     cost_pred=1, cost_stab=1e9, cost_cond=1e9,
                     evidence_budget=2)
        graph = BeliefGraph(cfg)
        graph.add(Hypothesis("gene:T1:G", "gene", 0, 2, importance=1))
        graph.add(Hypothesis("gene:T2:G", "gene", 1, 2, importance=1))
        for _ in range(2):
            pair = graph.next_pair()
            self.assertIsNotNone(pair)
            self.assertEqual(pair[1], "pred")
            graph.acquire(pair[0], pair[1], .1)
        self.assertIsNone(graph.next_pair())

    def test_budget_pairs_mandatory_evidence_when_enabled(self):
        cfg = Config(parent_expansion="screened", max_real_targets=101,
                     complete_mandatory_evidence=True, evidence_budget=2)
        graph = BeliefGraph(cfg)
        graph.add(Hypothesis("gene:T1:G", "gene", 0, 2, importance=1))
        graph.add(Hypothesis("gene:T2:G", "gene", 1, 2, importance=1))
        first = graph.next_pair()
        self.assertIsNotNone(first)
        graph.acquire(first[0], first[1], 1.0)
        second = graph.next_pair()
        self.assertEqual(second[0], first[0])
        self.assertEqual({first[1], second[1]}, {"pred", "stab"})
        graph.acquire(second[0], second[1], 1.0)
        self.assertEqual(graph.nodes[first[0]].state, "Supported")

    def test_gene_budget_priority_can_precede_module_query(self):
        cfg = Config(parent_expansion="screened", max_real_targets=101,
                     gene_priority_bonus=1.0, evidence_budget=1)
        graph = BeliefGraph(cfg)
        graph.add(Hypothesis("module:T:0", "module", 0, 0, importance=1))
        graph.add(Hypothesis("gene:T:G", "gene", 0, 1, importance=1))
        self.assertEqual(graph.next_pair()[0], "gene:T:G")

    def test_ap(self):
        labels = np.array([1, 0, 1])
        scores = np.array([0.9, 0.5, 0.7])
        self.assertAlmostEqual(average_precision(labels, scores), 1.0)
        self.assertAlmostEqual(average_precision(labels, np.zeros(3)), 2 / 3)

    def test_signed_prediction_gain_ranking(self):
        rows = [{"candidate": 1, "pred_gain": -0.2, "score": 9.0},
                {"candidate": 1, "pred_gain": -0.1, "score": 9.0},
                {"candidate": 1, "pred_gain": 0.1, "score": 9.0},
                {"candidate": 0, "pred_gain": None, "score": 9.0}]
        rank_candidate_prediction_gains(rows)
        self.assertEqual([row["score"] for row in rows], [1/3, 2/3, 1.0, 0.0])

    def test_reduced_fit_can_reuse_full_penalty(self):
        rng = np.random.default_rng(99)
        x = rng.normal(size=(60, 3))
        y = 2 * x[:, 0] + rng.normal(size=60)
        cfg = Config(fit_iterations=40)
        full = fit_additive(x, y, [0, 1, 2], cfg)
        reduced = fit_additive(x, y, [1, 2], cfg, penalty_override=full.penalty)
        self.assertGreater(full.penalty, 0)
        self.assertEqual(reduced.penalty, full.penalty)

    def test_shared_penalty_used_by_predictive_evidence(self):
        rng = np.random.default_rng(123)
        x = rng.normal(size=(80, 3))
        y = x[:, 0] + rng.normal(size=80)
        cfg = Config(nested_penalty_policy="shared_full", fit_iterations=20)
        engine = LazyEvidence(x, y, [0, 1, 2], cfg, seed=4)
        with patch("heargrn.pipeline.fit_additive", wraps=fit_additive) as fit:
            engine.query(0, "pred")
        penalties = [call.kwargs["penalty_override"] for call in fit.call_args_list
                     if call.kwargs.get("penalty_override") is not None]
        self.assertEqual(len(penalties), cfg.inference_folds)
        self.assertTrue(all(value > 0 for value in penalties))

    def test_stage_specific_penalties_reach_only_their_stages(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            data = root / "data"
            data.mkdir()
            values = np.random.default_rng(37).normal(size=(60, 5))
            with (data / "ExpressionData.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow([""] + [f"c{i}" for i in range(60)])
                for j in range(5):
                    writer.writerow([f"G{j}"] + values[:, j].tolist())
            cfg = Config(modules=2, lambda_ratio=.3,
                         lambda_module_screen=.1, lambda_gene_screen=.2,
                         lambda_evidence=.4, parent_expansion="screened",
                         tau_module=0, tau_gene=0, screen_repeats=1,
                         bootstraps=1, fit_iterations=20, evidence_budget=100)
            with patch("heargrn.pipeline.screen_frequency", wraps=screen_frequency) as screen, \
                 patch("heargrn.pipeline.fit_additive", wraps=fit_additive) as fits:
                result = run_dataset(data, root / "output", cfg, tf_names={"G0"})
            ratios = [call.args[3].lambda_ratio for call in screen.call_args_list]
            self.assertEqual(ratios[:result["modules"]], [.1] * result["modules"])
            self.assertEqual(ratios[result["modules"]:], [.2] * result["target_genes"])
            self.assertIn(.4, [call.args[3].lambda_ratio for call in fits.call_args_list])

    def test_by_adjust_and_heldout_null(self):
        p = np.array([0.001, 0.02, 0.8])
        q = by_adjust(p)
        self.assertTrue(np.all(q >= p))
        self.assertTrue(np.all(np.diff(q) >= 0))
        self.assertEqual(heldout_loss_test(np.zeros(25)), (0.0, 0.0, 1.0))

    def test_reference_network_cannot_change_predictions(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            dataset = root / "data"
            dataset.mkdir()
            rng = np.random.default_rng(42)
            values = rng.normal(size=(200, 4))
            with (dataset / "ExpressionData.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow([""] + [f"c{i}" for i in range(200)])
                for j in range(4):
                    writer.writerow([f"G{j}"] + values[:, j].tolist())
            reference = dataset / "refNetwork.csv"
            cfg = Config(screen_repeats=1, bootstraps=1, fit_iterations=20,
                         calibration_fraction=0.25)
            reference.write_text("Gene1,Gene2,Type\nG0,G1,+\n", encoding="utf-8")
            run_dataset(dataset, root / "a", cfg, tf_names={"G0"})
            reference.write_text("Gene1,Gene2,Type\nG0,G2,-\n", encoding="utf-8")
            run_dataset(dataset, root / "b", cfg, tf_names={"G0"})
            def predictions(name):
                with (root / name / "predicted_edges.csv").open(newline="") as stream:
                    rows = list(csv.DictReader(stream))
                return [{k: v for k, v in row.items() if k != "reference_edge"} for row in rows]
            self.assertEqual(predictions("a"), predictions("b"))
            self.assertEqual((root / "a" / "predictive_calibration.csv").read_bytes(),
                             (root / "b" / "predictive_calibration.csv").read_bytes())
            split = __import__("json").loads((root / "a" / "splits.json").read_text())
            self.assertFalse(set(split["evidence_indices"]) & set(split["calibration_indices"]))

    def test_all_gene_module_screen_excludes_own_genes(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            data = root / "data"
            data.mkdir()
            values = np.random.default_rng(8).normal(size=(60, 5))
            with (data / "ExpressionData.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow([""] + [f"c{i}" for i in range(60)])
                for j in range(5):
                    writer.writerow([f"G{j}"] + values[:, j].tolist())
            run_dataset(data, root / "output",
                        Config(screen_repeats=1, bootstraps=1, fit_iterations=20),
                        tf_names=None)
            import json
            modules = json.loads((root / "output" / "modules.json").read_text())
            screen = json.loads((root / "output" / "screening.json").read_text())
            for module in modules:
                self.assertFalse(set(module["genes"]) &
                                 set(screen["module_frequency"][str(module["id"])]))


if __name__ == "__main__":
    unittest.main()

import unittest
import tempfile
from pathlib import Path

import numpy as np

from evaluate_external import evaluate, topk_partial


class ExternalEvaluationTests(unittest.TestCase):
    def test_top_k_boundary_tie_reports_range(self):
        labels = np.array([1, 1, 0, 0])
        scores = np.array([0.9, 0.5, 0.5, 0.5])
        result = topk_partial(labels, scores, 2)
        self.assertEqual(result["known_hits_min"], 1)
        self.assertEqual(result["known_hits_max"], 2)
        self.assertAlmostEqual(result["known_hits_tie_expected"], 1 + 1 / 3)

    def test_mouse_symbol_case_matches_reference(self):
        with tempfile.TemporaryDirectory() as temporary:
            folder = Path(temporary)
            prediction = folder / "prediction.csv"
            reference = folder / "reference.csv"
            prediction.write_text("regulator,target,score,candidate,state\nAdnp,Mis18bp1,0.7,1,Supported\n",
                                  encoding="utf-8")
            reference.write_text("Gene1,Gene2\nADNP,MIS18BP1\n", encoding="utf-8")
            result = evaluate(prediction, reference, None, folder / "result.json")
            self.assertEqual(result["known_reference_pairs"], 1)


if __name__ == "__main__":
    unittest.main()

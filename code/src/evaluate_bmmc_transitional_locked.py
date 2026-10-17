"""Evaluate locked new-rule model on reserved transitional B structural labels."""
from pathlib import Path

import evaluate_bmmc_cd8_locked as evaluator

evaluator.ROOT = Path("result/bmmc_transitional_b_holdout")
evaluator.LOCK = Path("result/parent_expansion_search/locked_config.json")

if __name__ == "__main__":
    evaluator.main(expected_selected=None)

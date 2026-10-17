"""Evaluate locked score model on reserved Erythroblast structural labels."""
from pathlib import Path

import evaluate_bmmc_cd8_locked as evaluator

evaluator.ROOT = Path("result/bmmc_ery_holdout")
evaluator.LOCK = Path("result/edge_score_search/locked_config.json")

if __name__ == "__main__":
    evaluator.main(expected_selected=None)

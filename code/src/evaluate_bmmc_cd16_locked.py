"""Exploratory locked score transfer against approximate Mon reference."""
from pathlib import Path
import evaluate_bmmc_cd8_locked as evaluator
evaluator.ROOT=Path("result/bmmc_cd16_exploratory")
evaluator.LOCK=Path("result/edge_score_search/locked_config.json")
if __name__=="__main__":
    evaluator.main(expected_selected=None)

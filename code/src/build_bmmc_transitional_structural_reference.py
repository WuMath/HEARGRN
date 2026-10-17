"""Build reserved transitional B reference after new-rule parameters are locked."""
from pathlib import Path

import build_bmmc_cd8_structural_reference as builder

builder.ROOT = Path("result/bmmc_transitional_b_holdout")

if __name__ == "__main__":
    builder.main("tB", "result/parent_expansion_search/locked_config.json")

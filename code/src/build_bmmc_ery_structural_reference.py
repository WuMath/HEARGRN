"""Build Ery pCHi-C structural reference only after score selection is locked."""
from pathlib import Path

import build_bmmc_cd8_structural_reference as builder

builder.ROOT = Path("result/bmmc_ery_holdout")

if __name__ == "__main__":
    builder.main("Ery", "result/edge_score_search/locked_config.json")

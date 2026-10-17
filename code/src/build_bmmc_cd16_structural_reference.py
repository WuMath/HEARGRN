"""Exploratory Mon pCHi-C reference for CD16+ monocytes; subtype mismatch."""
from pathlib import Path
import build_bmmc_cd8_structural_reference as builder
builder.ROOT=Path("result/bmmc_cd16_exploratory")
if __name__=="__main__":
    builder.main("Mon", "result/edge_score_search/locked_config.json")

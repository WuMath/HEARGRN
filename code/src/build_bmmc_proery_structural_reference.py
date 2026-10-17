"""Build EP contact reference after ranking weights were locked."""
from pathlib import Path
import build_bmmc_cd8_structural_reference as builder
builder.ROOT=Path("result/bmmc_proery_holdout")
if __name__=="__main__":
    builder.main("EP", "result/edge_score_search/locked_config.json")

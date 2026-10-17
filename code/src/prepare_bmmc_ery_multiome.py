"""Matched Erythroblast RNA/ATAC input for multimodal comparators."""
from pathlib import Path

import prepare_bmmc_cd8_multiome as prep

prep.ROOT = Path("result/bmmc_ery_holdout")

if __name__ == "__main__":
    prep.main()

"""Matched RNA/ATAC inputs for exploratory CD16+ monocyte comparators."""
from pathlib import Path
import prepare_bmmc_cd8_multiome as prep
prep.ROOT=Path("result/bmmc_cd16_exploratory")
if __name__=="__main__":
    prep.main()

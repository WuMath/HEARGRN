"""Matched fallback RNA/ATAC input."""
from pathlib import Path
import prepare_bmmc_cd8_multiome as prep
prep.ROOT=Path("result/bmmc_proery_holdout")
if __name__=="__main__":
    prep.main()
